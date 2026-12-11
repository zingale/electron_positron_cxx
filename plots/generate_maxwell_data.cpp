#include <cstddef>
#include <vector>
#include <fstream>
#include <string>
#include <format>

#include "real_type.H"
#include "mp_math.H"
#include "maxwell_relations.H"
#include "util.H"

struct MaxwellError {
    real_t rho{};
    real_t T{};
    real_t err1{};
    real_t err2{};
    real_t err3{};
};


auto main() -> int
{

    const real_t Ye{0.5_rt};

    const std::vector<real_t> Ts{1.e4_rt, 1.e5_rt, 1.e6_rt, 1.e7_rt, 1.e8_rt, 1.e9_rt, 5.e9_rt, 1.e10_rt, 1.e11_rt};

    const real_t rho_min = 1.e-4_rt;
    const real_t rho_max = 1.e10_rt;
    const int npts = 71;

    const real_t dlogrho = (mp::log10(rho_max) - mp::log10(rho_min)) / static_cast<real_t>(npts-1);

    std::vector<real_t> rhos(npts, 0.0_rt);

    for (int i = 0; i < npts; ++i) {
        rhos[i] = mp::pow(10.0_rt, mp::log10(rho_min) + i * dlogrho);
    }

    std::string qnpts;
#if defined(QUAD20)
    qnpts = "20";
#elif defined(QUAD50)
    qnpts = "50";
#elif defined(QUAD100)
    qnpts = "100";
#elif defined(QUAD200)
    qnpts = "200";
#elif defined(QUAD400)
    qnpts = "400";
#elif defined(QUAD800)
    qnpts = "800";
#endif

    std::string precision;
#if defined(USE_BOOST256)
    precision = "256";
#elif defined(USE_FLOAT128)
    precision = "128";
#elif defined(USE_LONG_DOUBLE)
    precision = "80";
#else
    precision = "64";
#endif


    std::vector<MaxwellError> max_err(Ts.size() * rhos.size());

    #pragma omp parallel for collapse(2)
    for (std::size_t it = 0; it < Ts.size(); ++it) {
        for (std::size_t ir = 0; ir < rhos.size(); ++ir) {

            const auto T = Ts[it];
            const auto rho = rhos[ir];

            const std::size_t idx = it * rhos.size() + ir;

            auto [scale1, error1] = maxwell_1<real_t>(rho, T, Ye);
            auto [scale2, error2] = maxwell_2<real_t>(rho, T, Ye);
            auto [scale3, error3] = maxwell_3<real_t>(rho, T, Ye);

            max_err[idx].rho = rho;
            max_err[idx].T = T;
            max_err[idx].err1 = error1;
            max_err[idx].err2 = error2;
            max_err[idx].err3 = error3;

        }
    }

    std::ofstream of(std::format("maxwell_p{}_npts{}.txt", precision, qnpts));

    for (const auto & m : max_err) {
        of << util::format("{:8.3g} {:8.3g} {:15.10g} {:15.10g} {:15.10g}\n",
                           m.T, m.rho, m.err1, m.err2, m.err3);
    }

}
