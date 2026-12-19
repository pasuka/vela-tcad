#include "vela/solver/LinearSystemSample.h"
#include <limits>
#include <locale>
#include <nlohmann/json.hpp>
#include <cmath>
#include <utility>
#include "LinearCapture.h"
#include "LinearBackend.h"
#include <atomic>
#include <bit>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <stdexcept>
namespace vela::detail {
void captureNewtonMatrix(const std::string& path, const SparseMatrixd& matrix) {
    if (std::filesystem::exists(path)) throw std::runtime_error("Refusing to overwrite Newton matrix capture");
    static_assert(sizeof(double)==8 && sizeof(SparseMatrixd::StorageIndex)==4 && std::endian::native==std::endian::little);
    SparseMatrixd a=matrix; a.makeCompressed();
    std::ofstream out(path,std::ios::binary); out.exceptions(std::ios::badbit|std::ios::failbit);
    const auto bytes=[&](const void* p,std::size_t n){out.write(static_cast<const char*>(p),static_cast<std::streamsize>(n));};
    out.write("VELANJ01",8);
    for (std::uint64_t n : {std::uint64_t(a.rows()),std::uint64_t(a.cols()),std::uint64_t(a.nonZeros())}) bytes(&n,8);
    bytes(a.outerIndexPtr(),4*(a.cols()+1));bytes(a.innerIndexPtr(),4*a.nonZeros());bytes(a.valuePtr(),8*a.nonZeros());
}
void captureNewtonVectors(const std::string& path,const VectorXd& state,const VectorXd& residual,
                          const VectorXd& direction,const VectorXd& referenceVolts) {
    if(state.size()!=residual.size() || state.size()!=direction.size() || state.size()!=referenceVolts.size())
        throw std::invalid_argument("Newton capture vector sizes differ");
    if(std::filesystem::exists(path))throw std::runtime_error("Refusing to overwrite Newton vector capture");
    std::ofstream out(path);out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<"index,state_internal,residual,direction_internal,reference_V\n"<<std::setprecision(17);
    for(Eigen::Index i=0;i<state.size();++i)
        out<<i<<','<<state[i]<<','<<residual[i]<<','<<direction[i]<<','<<referenceVolts[i]<<'\n';
}
void captureLinearInput(const std::string& directory,const SparseMatrixd& a,const VectorXd& b,const VectorXd& x) {
    if(directory.empty() || a.rows()<30000 || a.rows()%3!=0) return;
    static std::atomic<unsigned> count=0;
    const auto index=count.fetch_add(1);if(index>=4)return;
    static_assert(sizeof(double)==8 && sizeof(SparseMatrixd::StorageIndex)==4 && std::endian::native==std::endian::little);
    const auto path=std::filesystem::path(directory)/("input_"+std::to_string(index)+".bin");
    if(std::filesystem::exists(path))throw std::runtime_error("Refusing to overwrite linear capture");
    std::ofstream out(path,std::ios::binary);out.exceptions(std::ios::badbit|std::ios::failbit);
    const auto bytes=[&](const void* p,std::size_t n){out.write(static_cast<const char*>(p),static_cast<std::streamsize>(n));};
    const auto size=[&](std::uint64_t n){bytes(&n,8);};
    const auto vector=[&](const VectorXd& v){size(v.size());bytes(v.data(),8*v.size());};
    bytes("VELALU02",8);size(index);size(index);
    size(a.rows());size(a.cols());size(a.nonZeros());
    bytes(a.outerIndexPtr(),4*(a.cols()+1));bytes(a.innerIndexPtr(),4*a.nonZeros());bytes(a.valuePtr(),8*a.nonZeros());
    vector(b);vector(x);
}
}


namespace vela {
LinearSystemSample::LinearSystemSample(std::filesystem::path output, Eigen::Index minRows)
    : output_(std::move(output)), minRows_(minRows)
{
    if (current_ || minRows_ <= 0 || output_.empty() || std::filesystem::exists(output_))
        throw std::invalid_argument("Linear sample requires a fresh directory and positive row count");
    current_ = this;
}

LinearSystemSample::~LinearSystemSample() { current_ = nullptr; }

namespace {
template<class Matrix, class Vector>
void writeSample(const std::filesystem::path& dir, const Matrix& a, const Vector& b,
                 const Vector& x, const std::string& backend)
{
    using Scalar = typename Matrix::Scalar;
    if (a.cols() != a.rows() || !a.rows() || a.rows() != b.size() || b.size() != x.size()
        || !b.allFinite() || !x.allFinite())
        throw std::invalid_argument("Invalid sampled system");
    if (!std::filesystem::create_directory(dir))
        throw std::runtime_error("Refusing to overwrite linear sample");
    std::ofstream out;
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.imbue(std::locale::classic());
    out.open(dir / "matrix.mtx");
    out << std::setprecision(std::numeric_limits<Scalar>::max_digits10)
        << "%%MatrixMarket matrix coordinate real general\n"
        << a.rows() << ' ' << a.cols() << ' ' << a.nonZeros() << '\n';
    for (Eigen::Index col = 0; col < a.outerSize(); ++col)
        for (typename Matrix::InnerIterator it(a, col); it; ++it) {
            if (!std::isfinite(it.value())) throw std::runtime_error("Nonfinite sample entry");
            out << it.row()+1 << ' ' << it.col()+1 << ' ' << it.value() << '\n';
        }
    out.close();
    out.open(dir / "vectors.csv");
    out << "rhs,direction\n";
    for (Eigen::Index i = 0; i < b.size(); ++i)
        out << b[i] << ',' << x[i] << '\n';
    out.close();
    const auto* policy = detail::findLinearBackend(backend);
    const bool promoted = policy && policy->promoted();
    const int bits = std::numeric_limits<Scalar>::digits;
    out.open(dir / "sample.json");
    out << nlohmann::json{{"backend",backend},{"rows",a.rows()},{"nnz",a.nonZeros()},
                          {"mantissa_bits",bits},
                          {"backend_mantissa_bits",promoted ? std::numeric_limits<long double>::digits : bits},
                          {"precision_mode",promoted ? "promoted" : "native"},
                          {"coordinates","linear_solver_input"}}.dump(2) << '\n';
    out.close();
}
} // namespace

void LinearSystemSample::record(const SparseMatrixd& a, const VectorXd& b, const VectorXd& x,
                                const std::string& backend) const
{
    writeSample(output_, a, b, x, backend);
    throw Complete{};
}

void LinearSystemSample::record(const ExtendedSparseMatrix& a, const ExtendedVector& b,
                                const ExtendedVector& x) const
{
    writeSample(output_, a, b, x, "extended_sparselu");
    throw Complete{};
}
} // namespace vela
