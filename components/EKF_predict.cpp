// ─────────────────────────────────────────────────────────────────────────────
// EKF_predict.cpp  —  OPTIMISED VERSION
//
// Key changes vs the matrix version:
//
//  1. No full Jacobian build — only F22 (the single nonlinear element of F that depends on the current state) is computed.
//     All other nonzero entries of F is computed directly from the Stribeck friction model. The rest of F
//     is constant and baked into the scalar equations below.
//
//  2. No F_d matrix — F_d = I + F*dt is never assembled. Instead, the
//     discretised elements are inlined as scalars (f11 = 1 + F22*dt, etc.)
//
//  3. P propagation via symbolic expansion — P_pred = F_d*P*F_d' + Q
//     was expanded symbolically in MATLAB Symbolic Toolbox, exploiting the
//     sparsity of F_d (only 5 nonzero off-diagonal entries). The result is
//     10 scalar equations for the upper triangle of P_pred, with intermediate
//     sigma variables (s1–s5) to avoid redundant multiplications.
//
//  4. Symmetry restored via triangularView — no aliasing, no temp matrix.
//
// Performance:
//      Non-optimal (F_d * P * F_d') : ~26µs  (steady state, CM7 @ 400Mhz)
//      This version (scalar expand)  : ~13µs  (steady state, CM7 @ 400MHz)
//      Gain                          : -50%  —  13µs saved per EKF step
// ─────────────────────────────────────────────────────────────────────────────

// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_predict.hpp"
#include "EKF_euler_step_Aug.hpp"
#include "EKF_utils.hpp"

EKF_PredictResult EKF_predict(const Eigen::Vector4f& x,
                              const Eigen::Matrix4f& P,
                              const Eigen::Matrix4f& Q,
                              float V,
                              float i_rk4_k,
                              float omega_rk4_k,
                              float dt)
{
    // ── state propagation ─────────────────────────────────────────────────
    Eigen::Vector4f x_pred = EKF_euler_step_Aug(x, V, i_rk4_k, omega_rk4_k, dt);

    // ── F22 — only nonlinear element of the Jacobian ──────────────────────
    // Stribeck friction model: dF/domega evaluated at current omega
    // All other nonzero F entries (F01=1, F22=-Rm/Lm, F23=1/Lm, F33=-1/tau)
    // are constant and absorbed directly into the scalar P equations below.
    static constexpr float BJ = 6.895330f;
    static constexpr float tcJ = 117.827967f;
    static constexpr float tsJ = 104.736000f;
    static constexpr float ws = 5.0f;
    static constexpr float eps_s = 0.5f;

    const float omega = x(1);

    // NORMAL (exact) — kept for reference, swap back if validation fails
    // const float sig1   = std::exp(-(omega * omega) / (ws * ws));
    // const float tanh_w = std::tanh(omega / eps_s);

    // OPTIMISED (fast clamp approx) — validated in MATLAB, near-zero error
    const float sig1 = fast_gauss_ws(omega, ws);
    const float tanh_w = fast_tanh_eps(omega, eps_s);

    const float F22 = ((tcJ - sig1 * (tcJ - tsJ)) * (tanh_w * tanh_w - 1.0f)) / eps_s - BJ - (2.0f * omega * tanh_w * sig1 * (tcJ - tsJ)) / (ws * ws);

    // f11 = (1,1) entry of F_d = I + F*dt — the only state-dependent element
    const float f11 = 1.0f + F22 * dt;

    // ── motor constants — baked into scalar P equations ───────────────────
    static constexpr float R_m = 1.438907f;
    static constexpr float L_m = 0.415e-3f;
    static constexpr float tau_d = 0.1f;

    const float dt2 = dt * dt;
    const float dt_Lm = dt / L_m;
    const float dt_taud = dt / tau_d;

    // s5 = (2,2) entry of F_d — electrical decay factor
    const float s5 = (R_m * dt / L_m) - 1.0f;

    // ── sigma intermediates — derived from symbolic expansion ─────────────
    // MATLAB index → C++ index:  P(r,c) [1-based] → P(r-1,c-1) [0-based]
    const float s4 = P(1, 2) * s5 - dt_Lm * P(1, 3);    // P(2,3)*s5 - dt/Lm*P(2,4)
    const float s3 = P(2, 3) * s5 - dt_Lm * P(3, 3);    // P(3,4)*s5 - dt/Lm*P(4,4)
    const float s2 = (P(0, 1) + dt * P(1, 1)) * f11;    // (P(1,2) + dt*P(2,2))*f11
    const float s1 = -P(1, 3) * f11 * (dt_taud - 1.0f); // -P(2,4)*f11*(dt/tau-1)

    // ── upper triangle of P_pred — symbolic scalar equations ─────────────
    Eigen::Matrix4f P_pred = Eigen::Matrix4f::Zero();

    P_pred(0, 0) = P(1, 1) * dt2 + 2.0f * P(0, 1) * dt + P(0, 0);
    P_pred(0, 1) = s2;
    P_pred(0, 2) = dt_Lm * (P(0, 3) + dt * P(1, 3)) - (P(0, 2) + dt * P(1, 2)) * s5;
    P_pred(0, 3) = -(P(0, 3) + dt * P(1, 3)) * (dt_taud - 1.0f);
    P_pred(1, 1) = P(1, 1) * f11 * f11;
    P_pred(1, 2) = f11 * (L_m * P(1, 2) + dt * P(1, 3) - R_m * dt * P(1, 2)) / L_m;
    P_pred(1, 3) = s1;
    P_pred(2, 2) = s5 * (P(2, 2) * s5 - dt_Lm * P(2, 3)) - dt_Lm * s3;
    P_pred(2, 3) = s3 * (dt_taud - 1.0f);
    P_pred(3, 3) = P(3, 3) * (dt_taud - 1.0f) * (dt_taud - 1.0f);

    // ── symmetrise — mirror upper → lower, no aliasing ───────────────────
    P_pred.triangularView<Eigen::StrictlyLower>() = P_pred.transpose().triangularView<Eigen::StrictlyLower>();
    P_pred += Q;

    EKF_PredictResult res;
    res.x_pred = x_pred;
    res.P_pred = P_pred;

    return res;
}