// ── EULER STEP — DISCRETIZATION ─────────────────────────────────────────
// Forward-Euler discretization, one ODE call instead of RK4's four.
//
//   x_next = x + dt * f(x, V)
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

Eigen::Vector4f EKF_euler_step_Aug(const Eigen::Vector4f& x, float V,
                                   float i_rk4_k, float omega_rk4_k, float dt);