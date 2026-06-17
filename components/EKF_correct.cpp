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

#include "EKF_correct.hpp"

EKF_CorrectResult EKF_correct(const Eigen::Vector4f& x_pred,
                              const Eigen::Matrix4f& P_pred,
                              const Eigen::Vector3f& z,
                              const Eigen::Matrix3f& R)
{
    // ── PHT = P * H' — H is [I3|0], so PHT is just first 3 cols of P ────
    Eigen::Matrix<float, 4, 3> PHT = P_pred.leftCols<3>();

    // ── S = H * PHT + R — H selects first 3 rows, so top-left 3x3 of P ──
    Eigen::Matrix3f S = P_pred.topLeftCorner<3, 3>() + R;

    // ── Kalman gain ───────────────────────────────────────────────────────
    Eigen::Matrix<float, 4, 3> K = PHT * S.inverse();

    // ── residual ──────────────────────────────────────────────────────────
    Eigen::Vector3f y = z - x_pred.head<3>();

    // ── state update ──────────────────────────────────────────────────────
    Eigen::Vector4f x_est = x_pred + K * y;

    // ── IKH = I - K*H — K*H puts first 3 cols of K, last col zero ────────
    Eigen::Matrix4f IKH = Eigen::Matrix4f::Identity();
    IKH.leftCols<3>() -= K;

    // ── covariance update — simple form (validated vs Joseph in MATLAB, equivalent for this system)
    Eigen::Matrix4f P_est = IKH * P_pred;

    // ── Joseph form — kept for reference, backUp in case of diverges ────
    // Eigen::Matrix4f P_est = IKH * P_pred * IKH.transpose() + K * R * K.transpose();

    EKF_CorrectResult res;
    res.x_est = x_est;
    res.P_est = P_est;
    res.K = K;
    res.innov = y;

    return res;
}