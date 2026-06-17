// ── MOTOR ODE (AUGMENTED) — FAST TANH/EXP ────────────────────────────────
// tanh/exp in the Stribeck friction term swapped for a clamp approximation
// (no hardware transcendental unit on CM7) — validated in MATLAB,
// max friction error 0.066, near-zero outside the transition zone.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

Eigen::Vector4f EKF_motor_ode_Aug(const Eigen::Vector4f& x, float V,
                                  float i_rk4_k, float omega_rk4_k);