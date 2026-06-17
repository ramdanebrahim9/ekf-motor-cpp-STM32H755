// ── MEASUREMENT JACOBIAN — H ─────────────────────────────────────────────
// dh/dx — h(x) just picks out [theta, omega, i], so H is constant: linear
// measurement model, no recompute needed every step.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

inline Eigen::Matrix<float, 3, 4> EKF_jacobian_H()
{
    Eigen::Matrix<float, 3, 4> H = Eigen::Matrix<float, 3, 4>::Zero();
    H(0, 0) = 1.0;
    H(1, 1) = 1.0;
    H(2, 2) = 1.0;
    return H;
}