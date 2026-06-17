// ── EKF CORRECTION STEP — VANILLA ───────────────────────────────────────
// Textbook EKF correct, no shortcuts — reference version.
//
//   S     = H*P*H' + R
//   K     = P*H'*inv(S)
//   x_est = x_pred + K*(z - h(x_pred))
//   P_est = (I-KH)*P*(I-KH)' + K*R*K'   // Joseph form

// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_correct.hpp"
#include "EKF_jacobian_H.hpp"

EKF_CorrectResult EKF_correct(const Eigen::Vector4f& x_pred,
                              const Eigen::Matrix4f& P_pred,
                              const Eigen::Vector3f& z,
                              const Eigen::Matrix3f& R)
{
    // ── measurement Jacobian — constant ───────────────────────────────────
    Eigen::Matrix<float, 3, 4> H = EKF_jacobian_H();

    // ── innovation covariance ─────────────────────────────────────────────
    Eigen::Matrix<float, 4, 3> PHT = P_pred * H.transpose();
    Eigen::Matrix3f S = H * PHT + R;

    // ── Kalman gain ───────────────────────────────────────────────────────
    Eigen::Matrix<float, 4, 3> K = PHT * S.inverse();

    // ── residual — h(x) = [theta, omega, i] = x(0:2) ─────────────────────
    Eigen::Vector3f y = z - x_pred.head<3>();

    // ── state update ──────────────────────────────────────────────────────
    Eigen::Vector4f x_est = x_pred + K * y;

    // ── covariance update — Joseph form ───────────────────────────────────
    Eigen::Matrix4f IKH = Eigen::Matrix4f::Identity() - K * H;
    Eigen::Matrix4f P_est = IKH * P_pred * IKH.transpose() + K * R * K.transpose();

    EKF_CorrectResult res;
    res.x_est = x_est;
    res.P_est = P_est;
    res.K = K;
    res.innov = y;

    return res;
}