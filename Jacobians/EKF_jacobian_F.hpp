// ── PROCESS JACOBIAN — F ─────────────────────────────────────────────────
// df/dx — mostly constant; F22 (friction term) is the only entry that
// depends on the state, recomputed every step from omega. Verified
// symbolically against the true derivative of the nonlinear ODE.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>
#include <cmath>

Eigen::Matrix4f EKF_jacobian_F(const Eigen::Vector4f& x);