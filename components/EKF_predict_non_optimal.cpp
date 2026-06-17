// ── EKF PREDICT STEP — VANILLA ──────────────────────────────────────────
// Textbook EKF predict, no shortcuts — reference version.
//
//   x_pred = f(x, dt)              // Euler step
//   F_d    = I + F*dt              // discretized Jacobian
//   P_pred = F_d*P*F_d' + Q        // full 4x4 covariance propagation
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_predict.hpp"
#include "EKF_euler_step_Aug.hpp"
#include "EKF_jacobian_F.hpp"

EKF_PredictResult EKF_predict(const Eigen::Vector4f& x,
                              const Eigen::Matrix4f& P,
                              const Eigen::Matrix4f& Q,
                              float V,
                              float i_rk4_k,
                              float omega_rk4_k,
                              float dt)
{
    // ── state propagation — Euler ─────────────────────────────────────────
    Eigen::Vector4f x_pred = EKF_euler_step_Aug(x, V, i_rk4_k, omega_rk4_k, dt);

    // ── compute continuous Jacobian at current x ──────────────────────────
    Eigen::Matrix4f F = EKF_jacobian_F(x);

    // ── discretize — first order Euler ───────────────────────────────────
    Eigen::Matrix4f F_d = Eigen::Matrix4f::Identity() + F * dt;

    // ── covariance propagation — full 4×4 multiply (bottleneck) ──────────
    Eigen::Matrix4f P_pred = F_d * P * F_d.transpose() + Q;

    EKF_PredictResult res;
    res.x_pred = x_pred;
    res.P_pred = P_pred;

    return res;
}