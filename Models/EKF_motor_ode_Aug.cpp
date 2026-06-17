// ── MOTOR ODE (AUGMENTED) — FAST TANH/EXP ────────────────────────────────
// tanh/exp in the Stribeck friction term swapped for a clamp approximation
// (no hardware transcendental unit on CM7) — validated in MATLAB,
// max friction error 0.066, near-zero outside the transition zone.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_motor_ode_Aug.hpp"
#include "EKF_utils.hpp"
#include <cmath>

Eigen::Vector4f EKF_motor_ode_Aug(const Eigen::Vector4f& x, float V,
                                  float i_rk4_k, float omega_rk4_k)
{
    // ── motor parameters ──────────────────────────────────────────────
    static constexpr float R = 1.438907;
    static constexpr float L = 0.415e-3;
    static constexpr float Ke = 0.132926;
    static constexpr float J = 1.263076e-4;
    static constexpr float BJ = 6.895330;
    static constexpr float tcJ = 117.827967;
    static constexpr float tsJ = 104.736000;
    static constexpr float ws = 5.0;
    static constexpr float eps_s = 0.5;
    static constexpr float tau_d = 0.1;

    float theta = x(0); // estimated
    float omega = x(1); // estimated
    float i = x(2);     // estimated
    float d = x(3);     // estimated

    // ── mechanical side — i_rk4 injected ─────────────────────────────
    // NORMAL (exact) — kept for reference, swap back if validation fails
    // float sgn = tanh(omega / eps_s);
    // float tmp = omega / ws;
    // float fric = sgn * (tcJ + (tsJ - tcJ) * exp(-(tmp * tmp))) + BJ * omega;

    // OPTIMISED (fast clamp approx) — validated in MATLAB, max friction error 0.066
    // skips tanh ~98% of range, skips exp ~74% of range, near-zero error
    float sgn = fast_tanh_eps(omega, eps_s);
    float fric = sgn * (tcJ + (tsJ - tcJ) * fast_gauss_ws(omega, ws)) + BJ * omega;

    float dtheta = omega;
    float domega = (Ke / J) * i_rk4_k - fric;

    // ── electrical side — omega_rk4 injected ─────────────────────────
    float di = (1.0 / L) * (V - R * i - Ke * omega_rk4_k + d);

    // ── disturbance — untouched ───────────────────────────────────────
    float dd = -d / tau_d;

    Eigen::Vector4f dx;
    dx(0) = dtheta;
    dx(1) = domega;
    dx(2) = di;
    dx(3) = dd;

    return dx;
}