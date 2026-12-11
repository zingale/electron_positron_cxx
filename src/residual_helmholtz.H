// The Helmholtz EOS uses d = rho * Y_e as its density coordinate. If
// F(d, T) is the specific Helmholtz free energy, Phi = d * F is the
// free energy per unit volume. The residual subtracts the value and
// tangent of Phi at zero net electron density.
//
//   G(d, T) = Phi(d, T) - Phi(0, T) - d * Phi_d(0, T)
//           = Phi(d, T) + P0(T) - mu0 * d
//
// P0 is the pressure of an equal electron and positron population.
// In the EOS rest-mass convention, mu0 = -N_A * m_e * c^2.
// Interpolating G isolates the small density dependence of the pair
// pressure. Recover pressure as P = P0 + d * G_d - G and its density
// derivative at fixed T and Y_e as Y_e * d * G_dd.

#ifndef RESIDUAL_HELMHOLTZ_H
#define RESIDUAL_HELMHOLTZ_H

#include <algorithm>
#include <limits>
#include <utility>

#include "electron_positron.H"

template <typename T>
struct ResidualHelmholtz {
    T G{};
    T dG_dd{};
    T dG_dT{};
    T d2G_dd2{};
    T d2G_dT2{};
    T d2G_dddT{};
    T d3G_dd2dT{};
    T d3G_dddT2{};
    T d4G_dd2dT2{};
};

template <typename T>
struct ZeroDensityTerms {
    T p{};
    T dp_dT{};
    T d2p_dT2{};

    // Net number response to eta, and its temperature derivatives at d = 0.
    T n_eta{};
    T dn_eta_dT{};
    T d2n_eta_dT2{};
};

template <typename T>
inline auto get_zero_density_terms(T temp) -> ZeroDensityTerms<T>
{
    const T beta = C::dbeta_dT * temp;

    // Equal electron and positron occupations at zero net density.
    const T eta = -1.0_rt / beta;
    const T eta_T = -eta / temp;
    const T eta_TT = -2.0_rt * eta_T / temp;
    const T beta_T = C::dbeta_dT;

    FermiIntegral<T> f12(0.5_rt, eta, beta);
    FermiIntegral<T> f32(1.5_rt, eta, beta);
    FermiIntegral<T> f52(2.5_rt, eta, beta);
    f12.evaluate(3);
    f32.evaluate(3);
    f52.evaluate(2);

    const T pcoeff = coeff * (2.0_rt / 3.0_rt) * C::rest_mass;
    const auto pressure = get_eta_beta_derivs<T, 2>(pcoeff, 0.5_rt, 5.0_rt,
                                                   beta, f32, f52, f32, f52).first;
    RhoTDerivs<T> eta_zero;
    eta_zero.dT = eta_T;
    eta_zero.dT2 = eta_TT;
    const auto p_thermo = chain_rule<T, 2>(pressure, eta_zero);

    const auto number = get_eta_beta_derivs<T>(coeff, 1.0_rt, 3.0_rt,
                                              beta, f12, f32, f12, f32).first;

    ZeroDensityTerms<T> zero;
    zero.p = 2.0_rt * pcoeff * beta * beta * mp::sqrt(beta) * (f32.F + 0.5_rt * beta * f52.F);
    zero.dp_dT = 2.0_rt * p_thermo.dT;
    zero.d2p_dT2 = 2.0_rt * p_thermo.dT2;
    // The positron contribution to the net-number susceptibility equals the electron contribution.
    zero.n_eta = 2.0_rt * number.deta;
    zero.dn_eta_dT = 2.0_rt * (eta_T * number.deta2 + beta_T * number.detadbeta);
    zero.d2n_eta_dT2 = 2.0_rt * (eta_TT * number.deta2 +
                                 eta_T * eta_T * number.deta3 +
                                 2.0_rt * eta_T * beta_T * number.deta2dbeta +
                                 beta_T * beta_T * number.detadbeta2);
    return zero;
}

template <typename T>
inline auto get_residual_helmholtz_terms(T d, T temp, const ZeroDensityTerms<T>& zero)
    -> std::pair<ResidualHelmholtz<T>, EOSState<T>>
{
    ElectronPositronEOS<T> eos;
    const auto state = eos.pe_state(d, temp, 1.0_rt);

    ResidualHelmholtz<T> residual;
    const T k_NA = C::k * C::N_A;
    const T net_number = C::N_A * d;

    // The tangent subtraction gives G(0, T) = G_d(0, T) = 0. Swapping
    // electrons and positrons reverses d and leaves G unchanged, so
    // the Taylor series starts with G = A(T) * d^2 / 2 + O(d^4).
    // At d = 0, n_eta = (partial n_net / partial eta)_T and n_net = N_A * d.
    // The relation G_d = N_A * k * T * (eta + 1 / beta) then gives
    // A(T) = G_dd(0, T) = N_A^2 * k * T / n_eta.
    //
    // With x = n_net / n_eta, the quadratic truncation error is O(x^2)
    // relative to G. Computing G via P - P0 instead gives a relative
    // roundoff error of order epsilon / x^2. These estimates balance
    // at x = epsilon^(1/4). The minimum cutoff of 1e-6 also avoids
    // subtracting nearly equal quadrature results in wide precision.
    const T roundoff_limit = mp::sqrt(mp::sqrt(std::numeric_limits<T>::epsilon()));
    const T dilute_limit = std::max(roundoff_limit, T(1.0e-6_rt));
    if (net_number <= dilute_limit * zero.n_eta) {
        const T log_derivative = zero.dn_eta_dT / zero.n_eta;
        const T normalized_second = zero.d2n_eta_dT2 / zero.n_eta;
        const T scale = k_NA * (C::N_A / zero.n_eta);

        // Differentiate the same quadratic term for all nine coefficients.
        const T curvature = scale * temp;
        const T curvature_T = scale * (1.0_rt - temp * log_derivative);
        const T curvature_TT = scale * (2.0_rt * (temp * log_derivative * log_derivative -
                                                 log_derivative) - temp * normalized_second);

        residual.d2G_dd2 = curvature;
        residual.d3G_dd2dT = curvature_T;
        residual.d4G_dd2dT2 = curvature_TT;
        residual.dG_dd = d * curvature;
        residual.d2G_dddT = d * curvature_T;
        residual.d3G_dddT2 = d * curvature_TT;
        residual.G = 0.5_rt * d * residual.dG_dd;
        residual.dG_dT = 0.5_rt * d * residual.d2G_dddT;
        residual.d2G_dT2 = 0.5_rt * d * residual.d3G_dddT2;
        return {residual, state};
    }

    // The solver's eta subtracts the electron rest mass. The full
    // chemical potential vanishes at d = 0 and equals G_d / N_A.
    residual.dG_dd = k_NA * temp * (state.eta + 1.0_rt / state.beta);
    residual.d2G_dddT = k_NA * (state.eta + temp * state.deta_dT);
    residual.d3G_dddT2 = k_NA * (2.0_rt * state.deta_dT + temp * state.d2eta_dT2);
    residual.d2G_dd2 = k_NA * temp * state.deta_drho;
    residual.d3G_dd2dT = k_NA * (state.deta_drho + temp * state.d2eta_drhodT);
    residual.d4G_dd2dT2 = k_NA * (2.0_rt * state.d2eta_drhodT + temp * state.d3eta_drhodT2);

    // From P = P0 + d G_d - G and its temperature derivatives.
    residual.G = d * residual.dG_dd - (state.p - zero.p);
    residual.dG_dT = d * residual.d2G_dddT - (state.dp_dT - zero.dp_dT);
    residual.d2G_dT2 = d * residual.d3G_dddT2 - (state.d2p_dT2 - zero.d2p_dT2);
    return {residual, state};
}

#endif
