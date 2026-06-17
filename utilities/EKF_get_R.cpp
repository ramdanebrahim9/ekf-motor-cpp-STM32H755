// ── ADAPTIVE MEASUREMENT NOISE (R) ───────────────────────────────────────
// R isn't constant — it's scheduled because the actual noise changes with
// speed and with whether we just got a fresh tick or not.
//
// r_i: current noise scaled by speed — ripple/ringing on the current
//      sense isn't flat across the range, so one fixed value would be
//      too tight at some speeds and too loose at others.
//
// r_theta / r_omega: depend on tick_fired. Just saw a tick edge -> trust
//      theta almost exactly and omega fairly tightly (k1, fresh data).
//      No tick this sample -> theta is only known to one tick's worth of
//      resolution, and omega is coasting on a stale estimate, so both get
//      loosened (k2). k1/k2 are themselves scheduled on V, since tick
//      timing gets noisier and sparser at low voltage.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_get_R.hpp"

Eigen::Matrix3f EKF_get_R(float V, float omega_rk4, bool tick_fired)
{
    // ── current noise — adaptive on omega ─────────────────────────────
    static const float w_table[10] = {6.5, 10.71, 17.0, 25.0, 31.0, 40.69, 47.94, 54.4, 63.5, 70.10};
    static const float R_table[10] = {0.095 * 2, 0.11 * 2, 0.145 * 2, 0.16 * 2, 0.16 * 2,
                                      0.1675 * 2, 0.185 * 2, 0.16 * 2, 0.145 * 2, 0.13 * 2};

    float w_clamped = fmax(w_table[0], fmin(w_table[9], omega_rk4));
    float r_i = EKF_interp1(w_table, R_table, 10, w_clamped);

    // ── theta + omega noise — adaptive on V, tick-scheduled ───────────
    static const float V_bp[7] = {0.0, 6.5, 7.5, 8.5, 10.0, 11.0, 12.0};
    static const float k1[7] = {0.15, 0.15, 0.90, 0.90, 0.90, 1.50, 2.00}; // trusted omega std
    static const float k2[7] = {1.0, 1.0, 4.0, 4.0, 4.0, 5.0, 5.0};        // coasting omega std

    float V_c = fmax(V_bp[0], fmin(V_bp[6], fabs(V)));
    float k1_v = EKF_interp1(V_bp, k1, 7, V_c);
    float k2_v = EKF_interp1(V_bp, k2, 7, V_c);

    static constexpr float tick_rad = (2.0 * M_PI) / (64.0 * 13.7335);

    float r_theta, r_omega;
    if (tick_fired)
    {
        r_theta = 1e-6; // sqrt(1e-12)
        r_omega = k1_v; // trusted omega std
    }
    else
    {
        r_theta = tick_rad;
        r_omega = k2_v; // coasting omega std
    }

    // ── assemble 3x3 R — [theta, omega, i] ───────────────────────────
    Eigen::Matrix3f R = Eigen::Matrix3f::Zero();
    R(0, 0) = r_theta * r_theta;
    R(1, 1) = r_omega * r_omega;
    R(2, 2) = r_i * r_i;

    return R;
}