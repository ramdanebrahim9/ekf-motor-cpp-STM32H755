// ── EKF CORRECTION STEP — OPTIMIZED ─────────────────────────────────────
// Two optimizations on top of the textbook correct step (see
// EKF_correct_non_optimal.cpp for the reference version):
//
// 1. H = [I3 | 0] is exploited directly. The measurement model only
//    observes theta, omega, and i — not the disturbance d — so every
//    multiply by H or H' is structurally just "take these 3 rows/
//    columns." Those multiplies are replaced with slices instead of real
//    matrix products, and the innovation covariance inverse shrinks to a
//    plain 3x3.
//
// 2. The covariance update uses the simple form (I - K*H) * P instead of
//    Joseph form. Joseph form is more numerically robust but costs two
//    extra 4x4 multiplies per step — this system doesn't get
//    ill-conditioned enough to need that extra margin, so it's dropped.
//    Joseph form is kept in EKF_correct_non_optimal.cpp as a fallback if
//    that assumption ever stops holding.
//
// Net effect: ~22µs/step gain over the non-optimal correct step, measured
// on STM32H755 CM7 @ 400MHz.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

struct EKF_CorrectResult
{
    Eigen::Vector4f x_est;
    Eigen::Matrix4f P_est;
    Eigen::Matrix<float, 4, 3> K;
    Eigen::Vector3f innov;
};

EKF_CorrectResult EKF_correct(const Eigen::Vector4f& x_pred,
                              const Eigen::Matrix4f& P_pred,
                              const Eigen::Vector3f& z,
                              const Eigen::Matrix3f& R);