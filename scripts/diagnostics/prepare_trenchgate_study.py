"""Create a disposable TrenchGate BV derivative study tree. Never patch the checkout."""
import argparse
from pathlib import Path
import shutil


def edit(file, *changes):
    text = file.read_text()
    for old, new in changes:
        if text.count(old) != 1:
            raise ValueError(f"unrecognized source in {file}: {old}")
        text = text.replace(old, new)
    file.write_text(text)


CONTROL = r"""
#pragma once
#include <cstdlib>
#include <fstream>
#include <set>
#include <stdexcept>
#include <string>

namespace vela::study {
inline int setting(const char* key, int fallback, int last) {
    if (const char* value=std::getenv(key)) {
        if (*value >= '0' && *value <= '0'+last && !value[1]) return *value-'0';
        throw std::invalid_argument(key);
    }
    return fallback;
}
inline const int mode=setting("VELA_STUDY_J",0,6);
inline const int duration=setting("VELA_STUDY_HOLD",1,9);
inline thread_local bool active=setting("VELA_STUDY_REPLAY",0,1);
inline bool high() { return active && (mode==1 || mode==4); }
inline bool mobility() { return active && (mode==2 || mode==5 || mode==6); }
inline bool generation() { return active && (mode==3 || mode==4 || mode==5); }
inline bool alpha() { return active && mode==6; }
inline bool electrode(unsigned long cell, bool original) {
    if (!std::getenv("VELA_STUDY_CELLS")) return original;
    static const auto cells=[] {
        std::ifstream in(std::getenv("VELA_STUDY_CELLS"));
        if (!in) throw std::runtime_error("missing electrode list");
        std::set<unsigned long> ids;
        unsigned long id;
        while (in >> id) ids.insert(id);
        if (!in.eof()) throw std::runtime_error("invalid electrode list");
        return ids;
    }();
    return cells.contains(cell);
}
struct Step {
    bool saved=active;
    template<class Trace> Step(Trace& trace) {
        active=false;
        if (!mode) return;
        // Last accepted writebacks in this bias attempt. No carry across retries.
        int left=duration;
        for (auto i=trace.rbegin()+1; i!=trace.rend() && left; ++i) {
            if (!(i->acceptedAlpha>0.)) continue;
            if (i->protectedElectrons || i->protectedHoles) { active=true; break; }
            --left;
        }
        if (active) {
            trace.back().derivativeMode="study_J"+std::to_string(mode);
            trace.back().derivativeReason="protected_population_writeback";
        }
    }
    ~Step() { active=saved; }
};
}
"""


def prepare(source, dest):
    # copytree refuses a pre-existing output directory
    shutil.copytree(source, dest, ignore=shutil.ignore_patterns(".git", "build", "build-*", "__pycache__"))
    inc = dest/"include/vela/equation"
    (inc/"DerivativeStudy.h").write_text(CONTROL)
    header = '#include "vela/equation/DerivativeStudy.h"\n'
    edit(inc/"SurfaceFields.h", ("#pragma once", "#pragma once\n"+header))
    edit(inc/"TransportMobility.h",
         ("    std::vector<ElementBoxPhuMobDerivative> result;\n    if(!(geometry>0))",
          "    std::vector<ElementBoxPhuMobDerivative> result;\n    if(study::mobility() || !(geometry>0))"),
         ("                    for(int z=0;z<3;++z) {\n                        const Real d=static_cast<Real>(weight*hfs.",
          "                    if (study::high()) hfs.fieldDerivative=0.;\n"
          "                    for(int z=0;z<3;++z) {\n                        const Real d=static_cast<Real>(weight*hfs."))
    av = inc/"PhuMobElementAvalancheAssembly.inl"
    edit(av,
         ("    const S forceN=impact.useElectricFieldAtGradQfContacts()&&contact?",
          "    const bool fallback=impact.useElectricFieldAtGradQfContacts()&&study::electrode(cid,contact);\n"
          "    const S forceN=fallback?"),
         ("    const S forceP=impact.useElectricFieldAtGradQfContacts()&&contact?", "    const S forceP=fallback?"),
         ("const S alphaN=", "S alphaN="), ("const S alphaP=", "S alphaP="),
         ("        forceP);", "        forceP);\n"
          "    if(study::alpha()){alphaN=S(localAdValue(alphaN));alphaP=S(localAdValue(alphaP));}"),
         ("const Real fieldDerivative = diagnosticFreezeMobilityQfChain && !contact && !interfaceParallel",
          "if(study::mobility()) return S(high.mobility);\n"
          "            const Real fieldDerivative = study::high() || (diagnosticFreezeMobilityQfChain && !contact && !interfaceParallel)"),
         ("        out.combined[k]=", """        if(study::generation()) {
            out.electron[k]=S(localAdValue(out.electron[k]));
            out.hole[k]=S(localAdValue(out.hole[k]));
        }
        out.combined[k]=""" ))
    edit(dest/"src/simulation/CoupledLoadLine.cpp",
         ('#include "vela/simulation/CoupledLoadLine.h"', header+'#include "vela/simulation/CoupledLoadLine.h"'),
         ("        auto selectedJacobian=", """        if(study::mode && (!fullDerivative || system_.automaticDerivativeRecovery ||
            system_.postProtectionDerivativeRecovery))
            throw std::invalid_argument("do not mix derivative policies");
        study::Step studyStep(result.trace);
        auto selectedJacobian="""))
    # Same restricted experimental PE and Bank-Rose path as the baseline.
    edit(dest/"src/solver/NewtonConfig.cpp",
         ('c.impactIonization.model != "none" || c.bandToBand.model != "none" ||\n         c.populationWriteback',
          '''(c.impactIonization.model != "none" &&
          !(c.impactIonization.model == "van_overstraeten" &&
            c.impactIonization.currentApproximation == "phumob_element_sg_best_vertex" &&
            c.impactIonization.sourceJacobianMode == "local_ad" &&
            c.mobility.usesInterfaceParallelHighField())) || c.bandToBand.model != "none" ||
         c.populationWriteback'''),
         ('        c.impactIonization.model != "none" ||\n        c.populationStoppingRule != "native_approx"),',
          '        (!c.poissonElectronInitialization && c.impactIonization.model != "none") ||\n'
          '        c.populationStoppingRule != "native_approx"),'))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("dest", type=Path)
    args = ap.parse_args()
    if args.dest.resolve().is_relative_to(args.source.resolve()):
        ap.error("choose a new directory outside the source tree")
    prepare(args.source, args.dest)
