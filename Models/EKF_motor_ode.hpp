// ── MOTOR ODE (AUGMENTED) — FAST TANH/EXP ────────────────────────────────
// tanh/exp in the Stribeck friction term swapped for a clamp approximation
// (no hardware transcendental unit on CM7) — validated in MATLAB,
// max friction error 0.066, near-zero outside the transition zone.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

Eigen::Vector2d EKF_motor_ode(const Eigen::Vector2d& x, float V);