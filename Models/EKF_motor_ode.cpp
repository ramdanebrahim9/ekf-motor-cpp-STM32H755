// ── MOTOR ODE (AUGMENTED) — FAST TANH/EXP ────────────────────────────────
// tanh/exp in the Stribeck friction term swapped for a clamp approximation
// (no hardware transcendental unit on CM7) — validated in MATLAB,
// max friction error 0.066, near-zero outside the transition zone.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_motor_ode.hpp"
#include "EKF_utils.hpp"
#include <cmath>

Eigen::Vector2d EKF_motor_ode(const Eigen::Vector2d& x, float V)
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

    float omega = x(0);
    float i = x(1);

    // ── friction model ────────────────────────────────────────────────
    // NORMAL (exact) — kept for reference, backUp in case of debug
    // float sgn = tanh(omega / eps_s);
    // float fric = sgn * (tcJ + (tsJ - tcJ) * exp(-pow(omega / ws, 2))) + BJ * omega;

    // OPTIMISED (fast clamp approx) — validated in MATLAB, max friction error 0.066
    // skips tanh ~98% of range, skips exp ~74% of range, near-zero error
    float sgn = fast_tanh_eps(omega, eps_s);
    float fric = sgn * (tcJ + (tsJ - tcJ) * fast_gauss_ws(omega, ws)) + BJ * omega;

    // ── ODEs ──────────────────────────────────────────────────────────
    float domega = (Ke / J) * i - fric;
    float di = (1.0 / L) * (V - R * i - Ke * omega);

    Eigen::Vector2d dx;
    dx(0) = domega;
    dx(1) = di;

    return dx;
}