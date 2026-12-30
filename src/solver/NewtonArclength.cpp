#include "NewtonInternal.h"
#include "vela/equation/BvMethodsCoupledRuntime.h"
#include "vela/solver/LinearSolver.h"
#include "vela/numerics/ExpansionProductSum.h"
#include "vela/numerics/WeightedSparseRows.h"
#include "vela/equation/SplitDDRuntime.h"
#include "vela/numerics/SplitContactVoltage.h"
#include "vela/simulation/CommonRelativeLinearSolve.h"
#include "vela/simulation/PrimaryVariableCoordinates.h"
#include "vela/solver/PopulationWriteback.h"
#include "PopulationStepControl.h"
#include "vela/core/PhysicalConstants.h"
#include "vela/core/RuntimeLog.h"
#include "vela/core/UnitScalingSystem.h"
#include "vela/equation/CellMaterials.h"
#include "vela/physics/CarrierStatistics.h"
#include <nlohmann/json.hpp>
#include <Eigen/SparseLU>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace vela {

using namespace newton_detail;

void NewtonSolver::enableBvQfContinuation(const DDSolution& seed)
{
    if (cfg_.coupledOperator != "bvmethods_tri3_qf" ||
        cfg_.stateVariables != "potential_quasi_fermi" ||
        cfg_.quasiFermiReference != "none" || cfg_.splitDDState ||
        cfg_.contactBoundaryMinorityElectronRelaxation || bvQfContinuation_)
        throw std::invalid_argument(
            "coupled_qf_recenter requires ordinary BVMethods potential_quasi_fermi "
            "without minority relaxation or another QF reference");
    auto assembler = makeArclengthAssembler(&seed);
    if (seed.hasConsistentPackedState() && seed.electronQfReference.size() &&
        seed.holeQfReference.size())
        assembler->setQuasiFermiReferenceFields(seed.electronQfReference, seed.holeQfReference);
    bvQfContinuation_ = std::move(assembler);
}

void NewtonSolver::recenterBvQfContinuation(VectorXd& accepted, VectorXd* previous)
{
    if (!bvQfContinuation_)
        throw std::logic_error("BVMethods QF continuation is not enabled");
    auto& assembler = *bvQfContinuation_;
    const int n = static_cast<int>(assembler.numNodes());
    if (accepted.size() != 3*n || (previous && previous->size() != 3*n))
        throw std::invalid_argument("Invalid BVMethods QF continuation state");
    const Real scale = assembler.usesScaledState() ? assembler.potentialScale() : 1.;
    auto en = assembler.electronQuasiFermiReferenceField();
    auto hp = assembler.holeQuasiFermiReferenceField();
    // Move only at accepted outer points. The secant history and all bordered
    // callbacks use this same frame until the next point has been accepted.
    for (int row = n; row < 3*n; ++row) {
        Real& origin = row < 2*n ? en[row-n] : hp[row-2*n];
        experimental::ExpansionProductSum value;
        value.add(origin);
        value.addProduct(accepted[row], scale);
        const auto [high, low] = value.parts();
        if (previous) {
            experimental::ExpansionProductSum relative;
            relative.add(origin);
            relative.add(-high);
            relative.addProduct((*previous)[row], scale);
            (*previous)[row] = relative.value() / scale;
        }
        origin = high;
        accepted[row] = low / scale;
    }
    assembler.setQuasiFermiReferenceFields(en, hp);
}

std::shared_ptr<CoupledDDAssembler> NewtonSolver::makeArclengthAssembler(
    const DDSolution* referenceState) const
{
    if (bvQfContinuation_)
        return bvQfContinuation_;
    const double Vt = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
    const MobilityModelConfig mobilityConfig = cfg_.mobility;
    RecombinationModelConfig recombinationConfig = cfg_.sourceConfig();
    const DDScalingSpec scaling = buildScalingSpec();
    auto assembler = std::make_shared<CoupledDDAssembler>(
        mesh_,
        matdb_,
        doping_,
        Vt,
        mobilityConfig,
        recombinationConfig,
        cfg_.bandgapNarrowing,
        cfg_.impactIonization,
        fixedCharges_,
        sheetCharges_,
        scaling,
        cfg_.carrierDiagonalFloor,
        cfg_.carrierStatistics,
        cfg_.electronQuantumPotential.couplingMode == "monolithic_box"
            ? cfg_.electronQuantumPotential : DensityGradientQuantumPotentialConfig{});
    configureAssemblerNumerics(*assembler, referenceState);
    assembler->setFermiNodeCache(cfg_.diagnosticFermiNodeCache);
    assembler->setStructureCache(cfg_.sequentialJacobianStructure);
    return assembler;
}

ArclengthSystem NewtonSolver::makeArclengthSystem(const std::string& activeContact,
                                                  Real biasFiniteDifferenceStep_V,
                                                  bool positiveDensityTrials,
                                                  const DDSolution* referenceState,
                                                  bool boundaryOnlyParameterDerivative) const
{
    if (positiveDensityTrials &&
        (usesFermiDirac(cfg_.carrierStatistics) || cfg_.electronQuantumPotential.enabled)) {
        throw std::invalid_argument(
            "NewtonSolver::makeArclengthSystem: positive density trials require "
            "classical Boltzmann carrier statistics without quantum potential.");
    }
    if (cfg_.compensatedPopulationState)
        throw std::invalid_argument("Compensated population state requires voltage-controlled Newton");
    if(cfg_.splitDDState)throw std::invalid_argument("Split DD arclength updates are not qualified");
    if (!(biasFiniteDifferenceStep_V > 0.0) ||
        !std::isfinite(biasFiniteDifferenceStep_V)) {
        throw std::invalid_argument(
            "NewtonSolver::makeArclengthSystem: biasFiniteDifferenceStep_V must be "
            "finite and positive.");
    }
    if (contactBiases_.find(activeContact) == contactBiases_.end()) {
        throw std::invalid_argument(
            "NewtonSolver::makeArclengthSystem: active contact '" + activeContact +
            "' is not present in the contact bias map.");
    }

    auto assembler = makeArclengthAssembler(referenceState);
    const NewtonSolver* self = this;
    const std::unordered_map<std::string, Real> baseBiases = contactBiases_;
    const Real h = biasFiniteDifferenceStep_V;
    const int nodeCount = static_cast<int>(mesh_.numNodes());
    const Real potentialScale = assembler->usesScaledState()
        ? assembler->potentialScale()
        : 1.0;

    auto biasesAt = [baseBiases, activeContact](Real lambda) {
        std::unordered_map<std::string, Real> biases = baseBiases;
        biases[activeContact] = lambda;
        return biases;
    };

    ArclengthSystem system;
    system.residual = [self, assembler, biasesAt](const VectorXd& x, Real lambda) {
        const CoupledDDBoundaryConditions bcs =
            self->buildBoundaryConditions(*assembler, biasesAt(lambda));
        return assembler->residual(x, bcs);
    };
    system.parameterDerivative =
        [self, assembler, biasesAt, h, boundaryOnlyParameterDerivative, nodeCount](const VectorXd& x, Real lambda) {
            const CoupledDDBoundaryConditions bcsPlus =
                self->buildBoundaryConditions(*assembler, biasesAt(lambda + h));
            const CoupledDDBoundaryConditions bcsMinus =
                self->buildBoundaryConditions(*assembler, biasesAt(lambda - h));
            if(boundaryOnlyParameterDerivative && assembler->usesBvMethodsOperator() && !assembler->usesPopulationState() &&
               bcsPlus.thermionic.empty() && bcsMinus.thermionic.empty() &&
               assembler->electronQuasiFermiReferenceField().isZero(0.) &&
               assembler->holeQuasiFermiReferenceField().isZero(0.)) {
                const auto sameKeys=[](const auto& a,const auto& b){
                    if(a.size()!=b.size())return false;
                    for(const auto& [node,value]:a)if(!b.contains(node))return false;
                    return true;
                };
                if(sameKeys(bcsPlus.psi,bcsMinus.psi)&&sameKeys(bcsPlus.phin,bcsMinus.phin)&&sameKeys(bcsPlus.phip,bcsMinus.phip)) {
                    // Keep one full finite-state check. Only the Dirichlet
                    // replacements depend on bias in this explicit profile.
                    // Subtract the original x-value expressions, rather than
                    // changing rounding by differentiating boundary values.
                    const auto base=assembler->residual(x,self->buildBoundaryConditions(*assembler,biasesAt(lambda)));
                    if(base.allFinite()) {
                        VectorXd plus=base,minus=base;
                        const auto replace=[&](const auto& a,const auto& b,int offset){
                            for(const auto& [node,value]:a)plus[offset+node]=x[offset+node]-value;
                            for(const auto& [node,value]:b)minus[offset+node]=x[offset+node]-value;
                        };
                        replace(bcsPlus.psi,bcsMinus.psi,0);replace(bcsPlus.phin,bcsMinus.phin,nodeCount);
                        replace(bcsPlus.phip,bcsMinus.phip,2*nodeCount);
                        return VectorXd((plus-minus)/(2.0*h));
                    }
                }
            }
            const VectorXd fPlus = assembler->residual(x, bcsPlus);
            const VectorXd fMinus = assembler->residual(x, bcsMinus);
            return VectorXd((fPlus - fMinus) / (2.0 * h));
        };
    system.jacobian =
        [self, assembler, biasesAt](const VectorXd& x, Real lambda) {
            const CoupledDDBoundaryConditions bcs =
                self->buildBoundaryConditions(*assembler, biasesAt(lambda));
            return assembler->assembleJacobian(x, bcs);
        };
    system.solveJacobian =
        [self, assembler, biasesAt](const VectorXd& x, Real lambda,
                                    const VectorXd& b, VectorXd& y) {
            const CoupledDDBoundaryConditions bcs =
                self->buildBoundaryConditions(*assembler, biasesAt(lambda));
            const SparseMatrixd jacobian = assembler->assembleJacobian(x, bcs);
            try {
                LinearSolver linear("sparselu");
                y = linear.solve(jacobian,b);
                return y.allFinite();
            } catch (const std::exception&) { return false; }
        };
    system.solveJacobianPair =
        [self, assembler, biasesAt](const VectorXd& x,
                                    Real lambda,
                                    const VectorXd& b1,
                                    const VectorXd& b2,
                                    VectorXd& y1,
                                    VectorXd& y2) {
            const CoupledDDBoundaryConditions bcs =
                self->buildBoundaryConditions(*assembler, biasesAt(lambda));
            const SparseMatrixd jacobian = assembler->assembleJacobian(x, bcs);
            try {
                LinearSolver linear("sparselu");
                y1 = linear.solve(jacobian,b1);
                y2 = linear.solve(jacobian,b2);
                return y1.allFinite() && y2.allFinite();
            } catch (const std::exception&) { return false; }
        };
    if(assembler->usesPopulationState()) {
        system.predictState=[self,assembler](const VectorXd& previous,const VectorXd& current,Real ratio) {
            (void)assembler->unpack(previous);(void)assembler->unpack(current);
            if(ratio==0.)return current;
            const double cutoff=self->cfg_.inputScaling.unitSystem().m3ToInternalConcentration(self->cfg_.populationPredictorLowDensity_cm3*1e6);
            auto next=predictPopulation(previous,current,ratio,cutoff);
            if(cutoff>0.) {
                int skipped=0;for(int k=current.size()/3;k<current.size();++k)if(current[k]>0.&&current[k]<=cutoff)++skipped;
                if(skipped)runtimeLogInfo("population_predictor_cutoff: skipped="+std::to_string(skipped));
            }
            // Constant populations are exact stationary predictor coordinates;
            // do not round them through exp(log(c)), especially at contacts.
            for(int k=current.size()/3;k<current.size();++k)
                if(previous[k]==current[k])next[k]=current[k];
            (void)assembler->unpack(next);return next;
        };
        // Only BVMethods can assemble its population tangents directly in
        // relative carrier columns. Legacy keeps its physical Jacobian and
        // the ordinary row/column equilibration for dilute states.
        if (assembler->usesBvMethodsOperator()) {
            system.jacobianInColumns=[self,assembler,biasesAt](const VectorXd& x,Real v,const VectorXd& columns){
                return assembler->populationJacobianInColumns(x,self->buildBoundaryConditions(*assembler,biasesAt(v)),columns);
            };
            system.bootstrapJacobianInColumns=[self,assembler,biasesAt](const VectorXd& x,Real v,const VectorXd& columns){
                return assembler->populationJacobianInColumns(x,self->buildBoundaryConditions(*assembler,biasesAt(v)),columns,true);
            };
            system.automaticDerivativeRecovery=cfg_.populationDerivativeRecovery=="automatic";
            system.postProtectionDerivativeRecovery=cfg_.populationDerivativeRecovery=="after_protection";
            system.protectedJacobian=[self,assembler,biasesAt](const VectorXd& x,Real v) {
                return assembler->populationProtectedJacobian(x,self->buildBoundaryConditions(*assembler,biasesAt(v)));
            };
            system.protectedJacobianInColumns=[self,assembler,biasesAt](const VectorXd& x,Real v,const VectorXd& columns) {
                return assembler->populationProtectedJacobian(x,self->buildBoundaryConditions(*assembler,biasesAt(v)),&columns);
            };
            system.bootstrapJacobian=[self,assembler,biasesAt](const VectorXd& x,Real v) {
                return assembler->populationBootstrapJacobian(x,self->buildBoundaryConditions(*assembler,biasesAt(v)));
            };
        } else if (cfg_.coupledOperator == "legacy" &&
                   cfg_.populationDerivativeRecovery == "after_protection") {
            // Change only the tangent after a protected population writeback.
            // The residual and terminal current keep the full mobility law.
            auto tangentConfig = cfg_;
            tangentConfig.mobility.jacobianFieldDerivatives = false;
            tangentConfig.populationDerivativeRecovery = "full";
            const NewtonSolver tangentSolver(mesh_, matdb_, doping_, contactBiases_,
                tangentConfig, fixedCharges_, sheetCharges_, contactSpecs_);
            const auto tangent = tangentSolver.makeArclengthAssembler(referenceState);
            system.postProtectionDerivativeRecovery = true;
            system.protectedJacobian = [self, tangent, biasesAt](const VectorXd& x, Real v) {
                return tangent->assembleJacobian(x, self->buildBoundaryConditions(*tangent, biasesAt(v)));
            };
            system.protectedJacobianInColumns = [jacobian = system.protectedJacobian](
                const VectorXd& x, Real v, const VectorXd& columns) {
                SparseMatrixd result = jacobian(x, v);
                result = result * columns.asDiagonal();
                return result;
            };
        }
        const double vt=thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs);
        system.columnScales=[assembler,nodeCount,potentialScale,vt](const ArclengthState& state) {
            (void)assembler->unpack(state.x);VectorXd scale=VectorXd::Ones(3*nodeCount+1);
            scale.head(nodeCount)=state.x.head(nodeCount).cwiseAbs().array()+vt/potentialScale;
            for(int i=0;i<nodeCount;++i)if(assembler->intrinsicDensity()[i]>0.) {
                scale[nodeCount+i]=state.x[nodeCount+i];scale[2*nodeCount+i]=state.x[2*nodeCount+i];
            }
            scale[3*nodeCount]=std::abs(state.lambda)+vt;return scale;
        };
        system.prescribedRows=[self,assembler,biasesAt,nodeCount](const VectorXd&,Real bias) {
            const auto b=self->buildBoundaryConditions(*assembler,biasesAt(bias));std::vector<int> rows;
            for(const auto& [i,v]:b.psi)rows.push_back(i);
            for(int i=0;i<nodeCount;++i) {
                if(assembler->intrinsicDensity()[i]<=0. || b.phin.contains(i))rows.push_back(nodeCount+i);
                if(assembler->intrinsicDensity()[i]<=0. || b.phip.contains(i))rows.push_back(2*nodeCount+i);
            }
            return rows;
        };
        system.makeTrial=[self,assembler,biasesAt,nodeCount,potentialScale,vt](const ArclengthState& before,const VectorXd& raw,Real dv,Real alpha) {
            const auto b=self->buildBoundaryConditions(*assembler,biasesAt(before.lambda));
            std::vector<bool> en(nodeCount),hp(nodeCount);
            for(int i=0;i<nodeCount;++i) {
                en[i]=assembler->intrinsicDensity()[i]>0. && !b.phin.contains(i);
                hp[i]=assembler->intrinsicDensity()[i]>0. && !b.phip.contains(i);
            }
            auto control=self->cfg_.populationUpdate;
            if(self->cfg_.populationMinimumDensity_cm3>0.)control.minimumDensity=self->cfg_.inputScaling.unitSystem().m3ToInternalConcentration(self->cfg_.populationMinimumDensity_cm3*1e6);
            auto c=makePopulationTrial(before.x,raw,alpha,en,hp,control);
            if(!c.flooredElectrons.empty()||!c.flooredHoles.empty())runtimeLogInfo("population_trial_floor: electrons="+
                std::to_string(c.flooredElectrons.size())+" holes="+std::to_string(c.flooredHoles.size()));
            if(self->cfg_.populationWriteback=="boltzmann_psi_compensated") {
                std::vector<bool> active(nodeCount);
                for(int i=0;i<nodeCount;++i)active[i]=assembler->intrinsicDensity()[i]>0.;
                // Contact populations also consume rounded psi. Their original
                // QF identities are checked by the unchanged residual/guards.
                c=compensateBoltzmannPsiWriteback(before.x,raw,std::move(c),potentialScale,vt,active);
            }
            (void)assembler->unpack(c.state);
            return ArclengthTrial{{c.state,before.lambda+c.alpha*dv},c.alpha,
                static_cast<int>(c.protectedElectrons.size()),static_cast<int>(c.protectedHoles.size())};
        };
        const auto matrix=system.jacobian;
        const auto rows=system.prescribedRows;
        system.solveJacobian=[matrix,rows](const VectorXd& x,Real v,const VectorXd& b,VectorXd& dx) {
            try{LinearSolver linear;dx=linear.solve(matrix(x,v),b,rows(x,v));return dx.allFinite();}
            catch(const std::exception&){return false;}
        };
        const auto evaluate=makeArclengthConvergenceEvaluator(activeContact);
        const auto block=cfg_.blockAbsoluteConvergence;
        system.convergenceSatisfied=[evaluate,block](const VectorXd& x,Real v) {
            const auto g=evaluate(x,v);
            const bool ceilings=block.mode!="enforce" || (g.blockNorms.psi<=block.psiResidualCeiling &&
                g.blockNorms.phin<=block.electronResidualCeiling && g.blockNorms.phip<=block.holeResidualCeiling);
            return ceilings && (!g.carrierRows.enforced || g.carrierRows.satisfied) &&
                (!g.globalContinuity.enforced || g.globalContinuity.satisfied);
        };
    }
    if (!assembler->usesPopulationState() && positiveDensityTrials) {
        const Real scaledThermalVoltage = thermalVoltageForInputs(cfg_.temperature_K, cfg_.unitScalingRefs) / potentialScale;
        system.trialState = [self, nodeCount, potentialScale, scaledThermalVoltage](
            const VectorXd& x, const VectorXd& deltaX, Real alpha) {
            if (x.size() != 3 * nodeCount || deltaX.size() != x.size() ||
                !x.allFinite() || !deltaX.allFinite() ||
                !std::isfinite(alpha) || alpha < 0.0) {
                throw std::invalid_argument("Invalid positive density trial state or step.");
            }
            VectorXd mapped = alpha * deltaX;
            for (int i = 0; i < nodeCount; ++i) {
                // Express the same Newton tangent in n,p coordinates. The
                // finite trial retains at least 10% of each old density;
                // log1p maps it back to quasi-Fermi potentials without the
                // enormous voltage steps caused by tiny minority densities.
                const Real relativeN = alpha * (deltaX(i) - deltaX(nodeCount + i)) /
                    scaledThermalVoltage;
                const Real relativeP = alpha * (deltaX(2 * nodeCount + i) - deltaX(i)) /
                    scaledThermalVoltage;
                mapped(nodeCount + i) = mapped(i) - scaledThermalVoltage *
                    std::log1p(std::max(-0.9, relativeN));
                mapped(2 * nodeCount + i) = mapped(i) + scaledThermalVoltage *
                    std::log1p(std::max(-0.9, relativeP));
            }
            applyConfiguredQuasiFermiStepCaps(
                mapped, self->cfg_, nodeCount, potentialScale, self->doping_);
            return VectorXd(x + mapped);
        };
    }
    if (!assembler->usesPopulationState() && !positiveDensityTrials && (cfg_.quasiFermiUpdateLimit_V > 0.0 ||
        cfg_.quasiFermiUpdateLimitMinority_V > 0.0)) {
        system.limitUpdate = [self, nodeCount, potentialScale](
            const VectorXd&, VectorXd& deltaX, Real& deltaLambda) {
            // A component-wise quasi-Fermi clip changes the bordered Newton
            // direction and can turn it into a non-descent direction for the
            // arclength constraint.  Uniformly scale the complete bordered
            // update so J dx + F_lambda d_lambda and the constraint row retain
            // the same first-order decrease.
            const Real scale = configuredQuasiFermiUniformStepScale(
                deltaX, self->cfg_, nodeCount, potentialScale, self->doping_);
            deltaX *= scale;
            deltaLambda *= scale;
        };
    }
    if(cfg_.populationStepFraction>0.) {
        const auto previousLimit=system.limitUpdate;
        const auto constraints=buildBoundaryConditions(*assembler,biasesAt(0.));
        const double fraction=cfg_.populationStepFraction;
        system.limitUpdate=[assembler,constraints,previousLimit,fraction](
            const VectorXd& x,VectorXd& dx,Real& dv) {
            if(previousLimit)previousLimit(x,dx,dv);
            const auto f=population_step::frame(*assembler,x,dx,constraints);
            const auto bound=population_step::relativeFractionToBoundary(f.relativeN,f.relativeP,f.active,fraction);
            dx*=bound.alpha;dv*=bound.alpha;
        };
        system.trialState=[assembler,constraints](const VectorXd& x,const VectorXd& dx,Real alpha) {
            const auto f=population_step::frame(*assembler,x,dx,constraints);
            return VectorXd(x+population_step::finiteStep(*assembler,f,dx,alpha));
        };
    }
    return system;
}

VectorXd NewtonSolver::packArclengthState(
    const DDSolution& state, const DDSolution* referenceState) const
{
    auto assembler = makeArclengthAssembler(referenceState);
    return packReferencedSolution(
        *assembler, state, CoupledDDBoundaryConditions{}, true);
}

DDSolution NewtonSolver::unpackArclengthState(
    const VectorXd& x, const DDSolution* referenceState) const
{
    auto assembler = makeArclengthAssembler(referenceState);
    return makeSolution(*assembler, x, 0);
}

std::function<DDSolution(const VectorXd&)>
NewtonSolver::makeArclengthStateUnpacker(const DDSolution* referenceState) const
{
    auto assembler = makeArclengthAssembler(referenceState);
    const NewtonSolver* self = this;
    return [self, assembler](const VectorXd& x) {
        return self->makeSolution(*assembler, x, 0);
    };
}

std::function<NewtonStateConvergenceEvaluation(const VectorXd&, Real)>
NewtonSolver::makeArclengthConvergenceEvaluator(const std::string& activeContact) const
{
    // Retain exactly the packed coordinates, including split QF tails. Repacking
    // via ordinary voltage vectors would erase small carrier/current signals.
    auto assembler = makeArclengthAssembler();
    const NewtonSolver* self = this;
    return [self, assembler, activeContact](const VectorXd& x, Real bias) {
        auto biases = self->contactBiases_;
        biases[activeContact] = bias;
        const auto bcs = self->buildBoundaryConditions(*assembler, biases);
        NewtonStateConvergenceEvaluation evaluation;
        std::vector<CoupledDDCarrierTermDiagnostic> constrained,unconstrained;
        if(assembler->usesBvMethodsOperator()) {
            auto physical=assembler->bvMethodsPhysicalDiagnostics(x,bcs);
            evaluation.blockNorms=blockResidualInfo(physical.residual,self->mesh_.numNodes());
            constrained=std::move(physical.constrainedTerms);unconstrained=std::move(physical.unconstrainedTerms);
        } else {
            evaluation.blockNorms=blockResidualInfo(assembler->residual(x,bcs),self->mesh_.numNodes());
            constrained=assembler->carrierContinuityEquationTermDiagnostics(x,bcs);
            unconstrained=assembler->carrierContinuityEquationTermDiagnostics(x, naturalCarrierBoundaries(bcs));
        }
        evaluation.carrierRows = evaluateCarrierRowConvergence(constrained,self->cfg_.carrierRowConvergence);
        std::vector<Index> electronContacts, holeContacts;
        for (const auto& [node, value] : bcs.phin) electronContacts.push_back(node);
        for (const auto& [node, value] : bcs.phip) holeContacts.push_back(node);
        evaluation.globalContinuity = evaluateGlobalContinuityClosure(
            unconstrained,
            electronContacts, holeContacts, self->cfg_.globalContinuityClosure);
        return evaluation;
    };
}

DDSolution NewtonSolver::refineBvDensity(
    const std::string& contact, Real bias, const VectorXd& packed,
    NewtonStateConvergenceEvaluation& checks, Real& norm, int& iterations) const
{
    auto assembler = makeArclengthAssembler();
    auto biases = contactBiases_;
    biases.at(contact) = bias;
    const auto bc = buildBoundaryConditions(*assembler,biases);
    const int n = mesh_.numNodes();
    const double vt = assembler->potentialScale();
    if (packed.size()!=3*n || !packed.allFinite() ||
        cfg_.populationUpdate.protection!="local_nonpositive")
        throw std::invalid_argument("BVMethods refinement requires finite density state and local_nonpositive");
    auto control=cfg_.populationUpdate;
    if (cfg_.populationMinimumDensity_cm3>0.)
        control.minimumDensity=cfg_.inputScaling.unitSystem().m3ToInternalConcentration(
            cfg_.populationMinimumDensity_cm3*1e6);
    bool protectedStep=false;
    VectorXd x = packed, low = VectorXd::Zero(3*n);
    VectorXd psi = x.head(n)*vt;
    for (int i=0;i<n;++i) low[i]=std::fma(x[i],vt,-psi[i]);
    std::vector<Index> electrons,holes;
    for (auto [node,_] : bc.phin) electrons.push_back(node);
    for (auto [node,_] : bc.phip) holes.push_back(node);
    LinearSolver linear;
    for (iterations=0;;++iterations) {
        BvMethodsCoupledRuntime runtime(*assembler,psi,low);
        const auto physical=runtime.physicalDiagnostics(x,bc);
        if (!physical.residual.allFinite())
            throw std::runtime_error("Nonfinite BVMethods refinement residual");
        norm=physical.residual.lpNorm<Eigen::Infinity>();
        checks.blockNorms=blockResidualInfo(physical.residual,n);
        checks.carrierRows=evaluateCarrierRowConvergence(physical.constrainedTerms,cfg_.carrierRowConvergence);
        checks.globalContinuity=evaluateGlobalContinuityClosure(
            physical.unconstrainedTerms,electrons,holes,cfg_.globalContinuityClosure);
        if ((checks.carrierRows.satisfied && checks.globalContinuity.satisfied) || iterations==6) {
            auto result=makeSolution(*assembler,x,0);
            result.populationPsi.resize(0);
            result.populationPotentialScale_V=0.;
            result.psi=psi;
            result.populationLow=low;
            return result;
        }
        VectorXd columns=VectorXd::Ones(3*n);
        for (int i=n;i<3*n;++i) if(x[i]>0.)columns[i]=x[i];
        auto matrix=runtime.jacobian(x,bc,protectedStep && cfg_.populationDerivativeRecovery=="after_protection",&columns);
        protectedStep=false;
        VectorXd rowMax=VectorXd::Zero(3*n);
        for (int col=0;col<matrix.outerSize();++col)
            for (SparseMatrixd::InnerIterator it(matrix,col);it;++it)
                rowMax[it.row()]=std::max(rowMax[it.row()],std::abs(it.value()));
        if (!rowMax.allFinite() || (rowMax.array()<=0.).any())
            throw std::runtime_error("Invalid BVMethods refinement tangent");
        for (int col=0;col<matrix.outerSize();++col)
            for (SparseMatrixd::InnerIterator it(matrix,col);it;++it)
                it.valueRef()/=rowMax[it.row()];
        const VectorXd step=linear.solve(matrix,-physical.residual.cwiseQuotient(rowMax));
        if (!step.allFinite()) throw std::runtime_error("Nonfinite density refinement step");
        for (int i=0;i<3*n;++i) {
            experimental::ExpansionProductSum sum;
            sum.add(i<n ? psi[i] : x[i]);
            sum.add(low[i]);
            sum.addProduct(step[i],i<n ? vt : columns[i]);
            const auto value=sum.parts();
            if (!std::isfinite(value.high) || !std::isfinite(value.low))
                throw std::runtime_error("Nonfinite BVMethods refinement candidate");
            if(i<n) {
                psi[i]=value.high;
                x[i]=psi[i]/vt;
            } else {
                // Match the native free-carrier projection. Discard the tail of a
                // projected update and always re-evaluate the full residual.
                const int node=i%n;
                const bool free = assembler->intrinsicDensity()[node]>0. &&
                    !(i<2*n ? bc.phin : bc.phip).contains(node);
                if (free && (value.high<=0. || value.high<control.minimumDensity)) {
                    x[i]=std::max(control.minimumDensity,
                                  value.high<=0. ? control.localRetainedFraction*x[i] : value.high);
                    low[i]=0.;
                    protectedStep |= value.high<=0.;
                    continue;
                }
                x[i]=value.high;
            }
            low[i]=value.low;
        }
    }
}

DensityUpdateErrorEvaluator NewtonSolver::makeArclengthUpdateErrorEvaluator(
    const std::string& activeContact,
    const DensityUpdateConvergenceConfig& config,
    bool includeContactVoltage) const
{
    validateDensityUpdateConvergence(config);
    if (cfg_.splitDDState || cfg_.electronQuantumPotential.enabled)
        throw std::invalid_argument("density update stopping requires classical isothermal DD");
    auto assembler = makeArclengthAssembler();
    std::size_t aliases = 0;
    bool foundContact = false;
    for (const auto& contact : mesh_.contacts()) {
        if (contact.name == activeContact) {
            aliases = contact.node_ids.size();
            foundContact = true;
        }
    }
    if (!foundContact || aliases == 0)
        throw std::invalid_argument("density update stopping requires a named nonempty contact");
    if (!includeContactVoltage)
        aliases = 0;
    const Real potentialScale = assembler->usesScaledState() ? assembler->potentialScale() : 1.;
    const Real densityToCm3 = cfg_.inputScaling.unitSystem().concentrationM3PerInternal()*1e-6;
    return [this, assembler, activeContact, config, aliases, potentialScale, densityToCm3](
        const VectorXd& before, const VectorXd& direction, const VectorXd& after,
        Real voltageAfter, Real rawVoltageDirection) {
        DensityUpdateError result;
        const int N = assembler->numNodes();
        if (before.size() != 3*N || direction.size() != 3*N || after.size() != 3*N ||
            !before.allFinite() || !direction.allFinite() || !after.allFinite()) return result;
        // Some contact laws change the free-carrier mask with applied bias.
        // Do not freeze a zero-bias mask for an entire continuation sweep.
        auto biases = contactBiases_;
        biases[activeContact] = voltageAfter;
        const auto bcs = buildBoundaryConditions(*assembler, biases);
        std::vector<bool> electronFree(N, true), holeFree(N, true);
        for (const auto& [node, value] : bcs.phin) electronFree[node] = false;
        for (const auto& [node, value] : bcs.phip) holeFree[node] = false;
        const auto [dn, dp] = assembler->carrierDensityTangent(before, direction);
        const auto n = assembler->electronDensity(after), p = assembler->holeDensity(after);
        DensityUpdateAccumulator<ArithmeticReal, Real> metric(config.digits);
        bool valid = true;
        for (int i=0; i<N; ++i) {
            metric.add(0, after(i)*potentialScale, direction(i)*potentialScale,
                       config.potentialReference_V);
            if (assembler->intrinsicDensity()[i] > 0. && electronFree[i]) {
                valid = valid && n(i)>0.;
                metric.add(1, n(i)*densityToCm3, dn(i)*densityToCm3, config.electronReference_cm3);
            }
            if (!cfg_.poissonElectronInitialization &&
                assembler->intrinsicDensity()[i] > 0. && holeFree[i]) {
                valid = valid && p(i)>0.;
                metric.add(2, p(i)*densityToCm3, dp(i)*densityToCm3, config.holeReference_cm3);
            }
        }
        for (std::size_t i=0; i<aliases; ++i)
            metric.add(3, voltageAfter, rawVoltageDirection, config.contactReference_V);
        return metric.finish(valid);
    };
}

ArclengthScalarFunctional NewtonSolver::makeArclengthContactCurrentFunctional(
    const std::string& contactName,
    Real currentScale,
    const DDSolution* referenceState) const
{
    if(cfg_.splitDDState)throw std::invalid_argument("Split terminal functional requires an explicit state");
    if (!std::isfinite(currentScale)) {
        throw std::invalid_argument(
            "NewtonSolver::makeArclengthContactCurrentFunctional: currentScale "
            "must be finite.");
    }
    const Contact* contact = nullptr;
    for (const Contact& candidate : mesh_.contacts()) {
        if (candidate.name == contactName) {
            contact = &candidate;
            break;
        }
    }
    if (contact == nullptr) {
        throw std::invalid_argument(
            "NewtonSolver::makeArclengthContactCurrentFunctional: unknown contact '" +
            contactName + "'.");
    }

    auto assembler = makeArclengthAssembler(referenceState);
    const int nodeCount = static_cast<int>(assembler->numNodes());
    VectorXd residualWeights = VectorXd::Zero(3 * nodeCount);
    for (Index node : contact->node_ids) {
        if (node >= static_cast<Index>(nodeCount))
            continue;
        const int row = static_cast<int>(node);
        // ContactCurrent::computeFromResidual uses
        // I=I_n-I_p=-q*r_n*scale+q*r_p*scale.
        residualWeights(nodeCount + row) -= constants::q;
        residualWeights(2 * nodeCount + row) += constants::q;
    }
    const Real continuityScale = assembler->continuityResidualScale();
    const Real scale = currentScale * continuityScale;

    ArclengthScalarFunctional functional;
    functional.value = [assembler, residualWeights, scale](
                           const VectorXd& x, Real) {
        const VectorXd residual =
            assembler->usesBvMethodsOperator()?assembler->bvMethodsTransportResidual(x,BvMethodsTransportPurpose::terminalValue):assembler->residual(x, CoupledDDBoundaryConditions{});
        return scale * residualWeights.dot(residual);
    };
    functional.linearize = [assembler, residualWeights, scale](
                               const VectorXd& x, Real) {
        const CoupledDDBoundaryConditions noBoundaryConditions;
        const VectorXd residual = assembler->usesBvMethodsOperator()?assembler->bvMethodsTransportResidual(x,BvMethodsTransportPurpose::terminalLinearization):assembler->residual(x, noBoundaryConditions);
        const SparseMatrixd jacobian =
            assembler->usesBvMethodsOperator()?assembler->bvMethodsTransportJacobian(x):assembler->assembleJacobian(x, noBoundaryConditions);
        ArclengthScalarLinearization result;
        result.value = scale * residualWeights.dot(residual);
        Eigen::Index unrelatedNonfinite=0;
        result.stateDerivative = scale * weightedSparseRows(jacobian,residualWeights,&unrelatedNonfinite);
        if(unrelatedNonfinite)runtimeLogInfo("terminal_current_derivative: excluded_unrelated_nonfinite="+
            std::to_string(unrelatedNonfinite)+" selected_derivative_finite="+
            std::to_string(result.stateDerivative.allFinite()));
        result.parameterDerivative = 0.0;
        return result;
    };
    if(assembler->usesPopulationState()&&assembler->usesBvMethodsOperator()) {
        functional.linearizeInColumns=[assembler,residualWeights,scale](const VectorXd& x,Real,const VectorXd& columns){
            ArclengthScalarLinearization result;
            result.value=scale*residualWeights.dot(assembler->bvMethodsTransportResidual(x,BvMethodsTransportPurpose::terminalLinearization));
            result.stateDerivative=scale*weightedSparseRows(assembler->bvMethodsTransportJacobianInColumns(x,columns),residualWeights);
            result.parameterDerivative=0.;return result;
        };
    }
    return functional;
}

NewtonSolver::DopingWellCurrent NewtonSolver::makeDopingWellCurrent(
    const std::string& contactName, Real currentScale, const DDSolution* referenceState) const
{
    if (!std::isfinite(currentScale) || cfg_.splitDDState ||
        cfg_.compensatedPopulationState || cfg_.coupledOperator != "legacy" ||
        cfg_.mobility.carrierCurrentDiscretization == "element_qf_gradient")
        throw std::invalid_argument("Doping-well current requires legacy edge SG and an ordinary packed state");
    const auto contact = std::find_if(mesh_.contacts().begin(), mesh_.contacts().end(),
        [&](const Contact& candidate) { return candidate.name == contactName; });
    const auto spec = contactSpecs_.find(contactName);
    if (contact == mesh_.contacts().end() || contact->node_ids.empty() ||
        !contactBiases_.contains(contactName) ||
        (spec != contactSpecs_.end() && spec->second.type != ContactType::Ohmic))
        throw std::invalid_argument("Doping-well current requires a biased ohmic contact");

    const auto polarity = [&](Index node) {
        const Real net = doping_.netDoping(node);
        return (net > 0.0) - (net < 0.0);
    };
    std::vector<std::vector<Index>> neighbors(mesh_.numNodes());
    for (const Cell& cell : mesh_.cells()) {
        const auto& material = matdb_.getMaterial(mesh_.getRegion(cell.region_id).material);
        if (!detail::isTransportMaterial(material))
            continue;
        for (std::size_t i = 0; i < cell.node_ids.size(); ++i) {
            const auto a = cell.node_ids[i];
            const auto b = cell.node_ids[(i + 1) % cell.node_ids.size()];
            if (polarity(a) != 0 && polarity(a) == polarity(b)) {
                neighbors[a].push_back(b);
                neighbors[b].push_back(a);
            }
        }
    }
    std::vector<bool> well(mesh_.numNodes());
    // A shorted source/body contact can own several disconnected wells.
    // Seed every contact vertex, but never traverse a junction. The union
    // cancels flux between wells owned by this same terminal.
    std::vector<Index> pending;
    for (const Index node : contact->node_ids) {
        if (polarity(node) == 0 || neighbors[node].empty())
            throw std::invalid_argument("Doping-well contact requires doped semiconductor connectivity");
        if (!well[node]) {
            well[node] = true;
            pending.push_back(node);
        }
    }
    const auto seeds = pending.size();
    for (std::size_t i = 0; i < pending.size(); ++i) {
        for (const Index neighbor : neighbors[pending[i]]) {
            if (!well[neighbor]) {
                well[neighbor] = true;
                pending.push_back(neighbor);
            }
        }
    }
    if (pending.size() == seeds)
        throw std::invalid_argument("Doping-well current requires interior semiconductor nodes");
    for (const auto& other : mesh_.contacts()) {
        if (other.name != contactName &&
            std::any_of(other.node_ids.begin(), other.node_ids.end(),
                [&](Index node) { return well[node]; }))
            throw std::invalid_argument("Doping well touches another contact: " + other.name);
    }

    auto assembler = makeArclengthAssembler(referenceState);
    const int count = static_cast<int>(mesh_.numNodes());
    VectorXd weights = VectorXd::Zero(3 * count);
    for (const Index node : pending) {
        weights(count + node) = -1.0;
        weights(2 * count + node) = 1.0;
    }
    const Real factor = constants::q * currentScale;
    DopingWellCurrent current;
    current.nodeCount = pending.size();
    current.components = [assembler, well = std::move(well), factor](const VectorXd& x) {
        const auto terms = assembler->dopingWellContinuity(x, well);
        return std::array<Real, 3>{-factor * terms[0], -factor * terms[1], factor * terms[2]};
    };
    current.functional.value = [components = current.components](const VectorXd& x, Real) {
        return components(x)[2];
    };
    current.functional.linearize = [assembler, weights = std::move(weights), factor,
        value = current.functional.value](const VectorXd& x, Real bias) {
        ArclengthScalarLinearization linearization;
        linearization.value = value(x, bias);
        // Internal flux pairs and pair sources cancel in the weighted row sum.
        // The packed state carries the voltage dependence at the ohmic rows.
        linearization.stateDerivative = (factor * assembler->continuityResidualScale()) *
            weightedSparseRows(assembler->assembleJacobian(x, {}), weights);
        linearization.parameterDerivative = 0.0;
        return linearization;
    };
    return current;
}

std::unordered_map<std::string, Real> NewtonSolver::evaluatePackedContactCurrents(
    const VectorXd& packed,Real currentScale) const {
    if(!std::isfinite(currentScale))throw std::invalid_argument("invalid current scale");
    auto assembler=makeArclengthAssembler();
    const int N=mesh_.numNodes();
    if(packed.size()!=3*N || !packed.allFinite())throw std::invalid_argument("invalid packed current state");
    const auto residual=assembler->residual(packed,{});
    const Real scale=currentScale*assembler->continuityResidualScale();
    std::unordered_map<std::string,Real> result;
    for(const auto& contact:mesh_.contacts()){
        VectorXd weights=VectorXd::Zero(3*N);
        for(auto node:contact.node_ids)if(node<static_cast<Index>(N)){
            weights(N+node)-=constants::q;weights(2*N+node)+=constants::q;
        }
        result[contact.name]=scale*weights.dot(residual);
    }
    return result;
}

Real NewtonSolver::evaluateStateTerminalCurrent(const DDSolution& state,
    const std::string& contactName,Real currentScale) const {
    if(!std::isfinite(currentScale))throw std::invalid_argument("Invalid terminal current scale");
    const Contact* contact=nullptr;
    for(const auto& c:mesh_.contacts())if(c.name==contactName)contact=&c;
    if(!contact)throw std::invalid_argument("Unknown terminal current contact");
    auto assembler=makeArclengthAssembler(cfg_.splitDDState?&state:nullptr);
    // This is read-only evaluation, not continuation. Restore the checkpoint's
    // exact QF coordinate frame instead of choosing a new geometric origin.
    if(state.packedLow.size()!=0 ||
       (!bvQfContinuation_ && assembler->usesBvMethodsOperator() && state.hasConsistentPackedState()))
        assembler->setQuasiFermiReferenceFields(state.electronQfReference,state.holeQfReference);
    if (state.populationLow.size()) {
        const auto terms = assembler->compensatedPopulationDiagnostics(
            state.psi,state.n,state.p,state.populationLow,{},assembler->usesBvMethodsOperator());
        vela::ArithmeticReal sum = 0.;
        for (Index node : contact->node_ids) {
            const auto& row = terms.unconstrainedTerms[node];
            sum += static_cast<vela::ArithmeticReal>(row.holeFlux) - row.electronFlux;
        }
        return static_cast<Real>(sum*constants::q*assembler->continuityResidualScale()*currentScale);
    }
    restoreElectronQuantumPotential(*assembler, state);
    const auto x=packReferencedSolution(*assembler,state,{});
    const auto residual=assembler->usesBvMethodsOperator()?assembler->bvMethodsTransportResidual(x,BvMethodsTransportPurpose::terminalValidation):assembler->residual(x,{});const int N=mesh_.numNodes();
    vela::ArithmeticReal sum=0;
    for(auto i:contact->node_ids)sum+=static_cast<vela::ArithmeticReal>(residual(2*N+i))-static_cast<vela::ArithmeticReal>(residual(N+i));
    return static_cast<Real>(sum*static_cast<vela::ArithmeticReal>(constants::q)*assembler->continuityResidualScale()*currentScale);
}

#include "ZeroLoadLineProbe.inl"

NewtonTerminalCurrentAdjointEvaluation
NewtonSolver::evaluateTerminalCurrentAdjoint(
    const DDSolution& state,
    const std::string& contactName,
    Real currentScale) const
{
    const auto biasIt = contactBiases_.find(contactName);
    if (biasIt == contactBiases_.end()) {
        throw std::invalid_argument(
            "NewtonSolver::evaluateTerminalCurrentAdjoint: contact '" +
            contactName + "' is not present in the contact bias map.");
    }

    const VectorXd x = packArclengthState(state);
    ArclengthSystem system = makeArclengthSystem(contactName);
    ArclengthScalarFunctional functional =
        makeArclengthContactCurrentFunctional(contactName, currentScale);
    const ArclengthScalarLinearization linearization =
        functional.linearize(x, biasIt->second);
    const SparseMatrixd jacobian = system.jacobian(x, biasIt->second);
    SparseMatrixd transpose = jacobian.transpose();
    transpose.makeCompressed();

    LinearSolver linearSolver;
    const VectorXd adjoint =
        linearSolver.solve(transpose, linearization.stateDerivative);
    const VectorXd residual =
        transpose * adjoint - linearization.stateDerivative;
    const Real derivativeNorm = linearization.stateDerivative.norm();

    NewtonTerminalCurrentAdjointEvaluation result;
    result.current = linearization.value;
    result.contactBias_V = biasIt->second;
    result.nodeCount = static_cast<int>(mesh_.numNodes());
    result.potentialScale_V = cfg_.inputScaling.isUnitScaling()
        ? buildScalingSpec().V0
        : 1.0;
    result.stateDerivativeNorm = derivativeNorm;
    result.adjointNorm = adjoint.norm();
    result.adjointResidualNorm = residual.norm();
    result.adjointRelativeResidual = result.adjointResidualNorm /
        std::max(derivativeNorm, std::numeric_limits<Real>::min());
    result.stateDerivative = linearization.stateDerivative;
    result.adjoint = adjoint;
    return result;
}

Real NewtonSolver::maxContactMajorityQuasiFermiDrop(const DDSolution& state) const
{
    return maxContactMajorityQuasiFermiDrop(state, {});
}

Real NewtonSolver::maxContactMajorityQuasiFermiDrop(
    const DDSolution& state,
    const std::vector<std::string>& contacts) const
{
    if (state.phin.size() < static_cast<int>(mesh_.numNodes()) ||
        state.phip.size() < static_cast<int>(mesh_.numNodes()) ||
        state.n.size() < static_cast<int>(mesh_.numNodes()) ||
        state.p.size() < static_cast<int>(mesh_.numNodes())) {
        return std::numeric_limits<Real>::infinity();
    }

    std::vector<bool> isAnyTransportContactNode(mesh_.numNodes(), false);
    for (const Contact& contact : mesh_.contacts()) {
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }
        for (Index node : contact.node_ids) {
            if (node < mesh_.numNodes())
                isAnyTransportContactNode[node] = true;
        }
    }

    Real maxDrop = 0.0;
    for (const Contact& contact : mesh_.contacts()) {
        if (!contacts.empty() &&
            std::find(contacts.begin(), contacts.end(), contact.name) ==
                contacts.end()) {
            continue;
        }
        const auto specIt = contactSpecs_.find(contact.name);
        if (specIt != contactSpecs_.end() &&
            specIt->second.type == ContactType::MetalGate) {
            continue;
        }
        std::vector<bool> isContactNode(mesh_.numNodes(), false);
        for (Index node : contact.node_ids) {
            if (node >= mesh_.numNodes())
                continue;
            isContactNode[node] = true;
        }
        for (Index e = 0; e < mesh_.numEdges(); ++e) {
            const Edge& edge = mesh_.getEdge(e);
            const bool n0Contact = isContactNode[edge.n0];
            const bool n1Contact = isContactNode[edge.n1];
            if (n0Contact == n1Contact)
                continue;
            // A boundary edge connecting two different contacts has no
            // contact-to-interior transport drop and must not contaminate a
            // contact-scoped branch guard.
            if (isAnyTransportContactNode[edge.n0] &&
                isAnyTransportContactNode[edge.n1]) {
                continue;
            }
            // A single electrode can span both n+ and p+ semiconductor.
            // Select the equilibrium majority species at this edge's contact
            // endpoint, not from an average over unrelated contact segments.
            // Compensated/undoped endpoints retain the guard on both species.
            const Index contactNode = n0Contact ? edge.n0 : edge.n1;
            const Real contactNetDoping = doping_.netDoping(contactNode);
            const bool electronMajority = contactNetDoping > 0.0;
            const bool holeMajority = contactNetDoping < 0.0;
            const int i = static_cast<int>(edge.n0);
            const int j = static_cast<int>(edge.n1);
            const bool electronTransportEdge =
                state.n(i) > 0.0 && state.n(j) > 0.0 &&
                std::isfinite(state.n(i)) && std::isfinite(state.n(j));
            const bool holeTransportEdge =
                state.p(i) > 0.0 && state.p(j) > 0.0 &&
                std::isfinite(state.p(i)) && std::isfinite(state.p(j));
            if ((electronMajority || !holeMajority) && electronTransportEdge) {
                const Real drop = state.hasReferencedElectronQuasiFermi()
                    ? static_cast<Real>(
                        (static_cast<vela::ArithmeticReal>(
                            state.electronQuasiFermiReferenceAt(j)) -
                         static_cast<vela::ArithmeticReal>(
                            state.electronQuasiFermiReferenceAt(i))) +
                        (static_cast<vela::ArithmeticReal>(state.phinIncrement(j)) -
                         static_cast<vela::ArithmeticReal>(state.phinIncrement(i))))
                    : state.phin(j) - state.phin(i);
                maxDrop = std::max(maxDrop, std::abs(drop));
            }
            if ((holeMajority || !electronMajority) && holeTransportEdge) {
                const Real drop = state.hasReferencedHoleQuasiFermi()
                    ? static_cast<Real>(
                        (static_cast<vela::ArithmeticReal>(
                            state.holeQuasiFermiReferenceAt(j)) -
                         static_cast<vela::ArithmeticReal>(
                            state.holeQuasiFermiReferenceAt(i))) +
                        (static_cast<vela::ArithmeticReal>(state.phipIncrement(j)) -
                         static_cast<vela::ArithmeticReal>(state.phipIncrement(i))))
                    : state.phip(j) - state.phip(i);
                maxDrop = std::max(maxDrop, std::abs(drop));
            }
        }
    }
    return maxDrop;
}

} // namespace vela
