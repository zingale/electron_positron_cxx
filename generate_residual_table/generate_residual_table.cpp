#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <exception>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

#include "progressbar.hpp"
#include "residual_helmholtz.H"
#include "util.H"

namespace {

struct GridAxis {
    real_t lo;
    real_t hi;
    std::size_t count;

    auto value(std::size_t index) const -> real_t
    {
        const real_t step = (hi - lo) / static_cast<real_t>(count - 1);
        return mp::pow(10.0_rt, lo + static_cast<real_t>(index) * step);
    }
};

auto parse_axis(char** args) -> GridAxis
{
    const std::string_view lo_text{args[0]};
    const std::string_view hi_text{args[1]};
    const std::string_view count_text{args[2]};
    double lo_check{}, hi_check{};
    std::size_t count{};
    const auto lo = std::from_chars(lo_text.data(), lo_text.data() + lo_text.size(), lo_check);
    const auto hi = std::from_chars(hi_text.data(), hi_text.data() + hi_text.size(), hi_check);
    const auto n = std::from_chars(count_text.data(), count_text.data() + count_text.size(), count);
    if (lo.ec != std::errc{} || lo.ptr != lo_text.data() + lo_text.size() ||
        hi.ec != std::errc{} || hi.ptr != hi_text.data() + hi_text.size() ||
        !std::isfinite(lo_check) || !std::isfinite(hi_check) ||
        n.ec != std::errc{} || n.ptr != count_text.data() + count_text.size() || count < 2) {
        throw std::invalid_argument("expected two finite log10 bounds and a point count of at least two");
    }

    const GridAxis axis{str_to_real_t(args[0]), str_to_real_t(args[1]), count};
    if (!(axis.lo < axis.hi && axis.value(0) > 0.0_rt &&
          axis.value(count - 1) <= std::numeric_limits<real_t>::max())) {
        throw std::invalid_argument("grid bounds must be increasing and give finite positive coordinates");
    }
    return axis;
}

struct TableNode {
    ResidualHelmholtz<real_t> residual;
    std::array<real_t, 4> eta;
    std::array<real_t, 4> number_density;
};

auto write_bicubic_row(std::ostream& out, const std::array<real_t, 4>& row) -> void
{
    out << util::format("{:.17g}  {:.17g}  {:.17g}  {:.17g}\n",
                        row[0], row[1], row[2], row[3]);
}

constexpr std::string_view usage =
    "usage: generate_residual_table [--with-dpdr] "
    "[log10_d_min log10_d_max d_pts log10_T_min log10_T_max T_pts]\n";

}

auto main(int argc, char** argv) -> int
try {
    if (argc == 2 && std::string_view(argv[1]) == "--help") {
        std::cout << usage;
        return 0;
    }
    const bool with_dpdr = argc > 1 && std::string_view(argv[1]) == "--with-dpdr";
    const int grid_start = with_dpdr ? 2 : 1;
    const int grid_args = argc - grid_start;
    if (grid_args != 0 && grid_args != 6) {
        std::cerr << usage;
        return 1;
    }

    const GridAxis density = grid_args ? parse_axis(argv + grid_start) :
                                       GridAxis{-10.0_rt, 12.0_rt, 1101};
    const GridAxis temperature = grid_args ? parse_axis(argv + grid_start + 3) :
                                           GridAxis{3.0_rt, 11.4_rt, 421};
    if (density.count > std::numeric_limits<std::size_t>::max() / temperature.count) {
        throw std::invalid_argument("grid size overflows");
    }
    const std::size_t node_count = density.count * temperature.count;

    std::vector<real_t> density_nodes(density.count);
    for (std::size_t i = 0; i < density.count; ++i) {
        density_nodes[i] = density.value(i);
    }

    std::vector<ZeroDensityTerms<real_t>> zero_density(temperature.count);
    std::vector<TableNode> nodes(node_count);
    std::vector<std::array<real_t, 4>> dpdr(with_dpdr ? node_count : 0);
    progressbar bar(node_count);

    #pragma omp parallel for schedule(static, 1)
    for (std::size_t j = 0; j < temperature.count; ++j) {
        const real_t T = temperature.value(j);
        const auto zero = get_zero_density_terms(T);
        zero_density[j] = zero;
        for (std::size_t i = 0; i < density.count; ++i) {
            const auto [residual, state] = get_residual_helmholtz_terms(density_nodes[i], T, zero);
            const std::size_t index = j * density.count + i;
            nodes[index] = {residual,
                            {state.eta, state.deta_drho, state.deta_dT, state.d2eta_drhodT},
                            {state.n, state.dn_drho, state.dn_dT, state.d2n_drhodT}};
            if (with_dpdr) {
                dpdr[index] = {state.dp_drho, state.d2p_drho2,
                               state.d2p_drhodT, state.d3p_drho2dT};
            }
            #pragma omp critical
            bar.update();
        }
    }

    constexpr auto precision = [] {
#if defined(USE_BOOST256)
        return 256;
#elif defined(USE_FLOAT128)
        return 128;
#elif defined(USE_LONG_DOUBLE)
        return 80;
#else
        return 64;
#endif
    }();

    constexpr auto qnpts = std::tuple_size_v<decltype(x_lag)>;
    const std::string filename = util::format("helm_residual_table_p{}_q{}.dat", precision, qnpts);
    std::ofstream out;
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out.open(filename);
    out << "# format: helmholtz_residual_v1\n"
        << "# generated with electron_positron_cxx\n"
        << "# git version: " << GIT_VERSION << '\n'
        << util::format("# log10(d_lo) = {}, log10(d_hi) = {}, d_pts = {}\n",
                        density.lo, density.hi, density.count)
        << util::format("# log10(T_lo) = {}, log10(T_hi) = {}, T_pts = {}\n",
                        temperature.lo, temperature.hi, temperature.count)
        << util::format("# precision = {} bits\n", precision)
        << util::format("# number of quadrature points = {}\n", qnpts);

    out << "# P0 P0_T P0_TT\n";
    for (const auto& zero : zero_density) {
        out << util::format("{:.17g}  {:.17g}  {:.17g}\n", zero.p, zero.dp_dT, zero.d2p_dT2);
    }

    out << "# G G_d G_T G_dd G_TT G_dT G_ddT G_dTT G_ddTT\n";
    for (const auto& node : nodes) {
        const auto& g = node.residual;
        out << util::format("{:.17g}  {:.17g}  {:.17g}  {:.17g}  {:.17g}  {:.17g}  {:.17g}  {:.17g}  {:.17g}\n",
                            g.G, g.dG_dd, g.dG_dT, g.d2G_dd2, g.d2G_dT2, g.d2G_dddT,
                            g.d3G_dd2dT, g.d3G_dddT2, g.d4G_dd2dT2);
    }

    out << "# eta eta_d eta_T eta_dT\n";
    for (const auto& node : nodes) {
        write_bicubic_row(out, node.eta);
    }

    out << "# n n_d n_T n_dT\n";
    for (const auto& node : nodes) {
        write_bicubic_row(out, node.number_density);
    }

    if (with_dpdr) {
        out << "# P_d P_dd P_dT P_ddT\n";
        for (const auto& row : dpdr) {
            write_bicubic_row(out, row);
        }
    }
    out.close();
    std::cout << '\n' << "Wrote " << filename << '\n';
    return 0;
}
catch (const std::exception& error) {
    std::cerr << "generate_residual_table: " << error.what() << '\n';
    return 1;
}
