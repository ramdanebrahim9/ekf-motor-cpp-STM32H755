// ── PROCESS NOISE (Q) ─────────────────────────────────────────────────
// theta/omega process noise are fixed — the encoder/RK4 model for those
// two states is trusted about the same regardless of operating point.
// current process noise (q_i) is scheduled on V instead, since the model
// mismatch in the current dynamics isn't flat across the voltage range —
// some regions track the real plant better than others.
// d (disturbance) gets a fixed small variance — it's a slow random-walk
// term, not something that needs to track V.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_get_Q.hpp"

Eigen::Matrix4f EKF_get_Q(float V)
{
    static const float V_table[10] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.5, 7.5, 8.5, 9.0, 10.0};
    static const float Q_table[10] = {
        0.025 * 0.45, 0.025 * 0.45, 0.025 * 0.45, 0.025 * 0.45,
        0.022 * 0.45, 0.033 * 0.45, 0.030 * 0.45, 0.033 * 0.45,
        0.0255 * 0.45, 0.018 * 0.45};

    // clamp
    float V_clamped = fmax(V_table[0], fmin(V_table[9], V));

    // interpolate
    float q_i = EKF_interp1(V_table, Q_table, 10, V_clamped);

    float q_d = 0.01;

    Eigen::Matrix4f Q = Eigen::Matrix4f::Zero();
    Q(0, 0) = 1e-8;      // theta — variance directly
    Q(1, 1) = 1e-4;      // omega — variance directly
    Q(2, 2) = q_i * q_i; // i     — adaptive, squared std
    Q(3, 3) = q_d * q_d; // d     — squared std

    return Q;
}