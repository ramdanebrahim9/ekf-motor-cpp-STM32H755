#include "EKF.hpp"
#include <cmath>

// ── EKF.cpp ──────────────────────────────────────────────────────────────
// Embedded EKF driver — static state, no heap, no instances. EKF::step()
// runs once per control-loop tick and wraps the full pipeline: tick
// decoding, the IIR-filtered mean current, the open-loop RK4 reference
// model, adaptive Q/R, predict, correct, and the disturbance clamp.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

// ── core EKF state ──────────────────────────────────────────────────────
EKF_State EKF::s_state;

// ── open-loop RK4 reference model — feeds i_rk4 / omega_rk4 ─────────────
Eigen::Vector2d EKF::s_x_rk4;

// ── tick / encoder tracking ──────────────────────────────────────────────
int32_t EKF::s_last_ticks = 0;
bool EKF::s_tick_fired = false;

// ── omega_dirty — causal tick-interval speed estimate ───────────────────
int32_t EKF::s_omega_dirty_ticks_prev = 0;
int32_t EKF::s_omega_dirty_samples_since_tick = 0;
float EKF::s_omega_dirty_held = 0.0f;
bool EKF::s_omega_dirty_initialized = false;

// ── IIR filters — mean current and post-filtered omega output ───────────
float EKF::s_iir_mean_i = 0.0;
float EKF::s_iir_omega_filt = 0.0f;
float EKF::s_omega_smooth = 0.0f;

// ── per-step EKF working buffers ─────────────────────────────────────────
Eigen::Matrix4f EKF::s_Q_k;
Eigen::Matrix3f EKF::s_R_k;
Eigen::Vector3f EKF::s_z_k;
Eigen::Matrix4f EKF::s_F_k;
Eigen::Matrix<float, 3, 4> EKF::s_H_k;
Eigen::Vector4f EKF::s_x_pred;
Eigen::Matrix4f EKF::s_P_pred;
Eigen::Vector3f EKF::s_innov;
Eigen::Matrix<float, 4, 3> EKF::s_K;

// ── disturbance clip — voltage-dependent offset lookup table ────────────
const float EKF::s_V_offset_table[12] = {
    1.193, 1.852, 2.881, 3.946, 5.077, 6.286,
    7.459, 8.404, 9.207, 10.034, 10.927, 11.902};
const float EKF::s_offset_table[12] = {
    0.0127, -0.0024, -0.0181, -0.0271, -0.0269, -0.0331,
    -0.0466, -0.0257, -0.0277, -0.0743, -0.0908, -0.1680};

// ── init ──────────────────────────────────────────────────────────────────
// Sets initial state/covariance, warm-starts the RK4 reference model and
// IIR filters from the same x0 the MATLAB EKF used for the slice.
void EKF::init()
{
    init(EKF_InitParams{});
}

void EKF::init(const EKF_InitParams& ic)
{
    s_state.x_est(0) = ic.theta_0;
    s_state.x_est(1) = ic.omega_0;
    s_state.x_est(2) = ic.i_0;
    s_state.x_est(3) = ic.d_0;

    s_state.P_est = Eigen::Matrix4f::Zero();
    s_state.P_est(0, 0) = 0.01 * 0.01;
    s_state.P_est(1, 1) = 0.5 * 0.5;
    s_state.P_est(2, 2) = 0.1 * 0.1;
    s_state.P_est(3, 3) = 0.08 * 0.08;

    s_x_rk4(0) = ic.omega_0;
    s_x_rk4(1) = ic.i_0;

    s_last_ticks = ic.tick_0;
    s_iir_mean_i = ic.i_0;
    s_iir_omega_filt = ic.omega_0;
}

// ── iir_update ────────────────────────────────────────────────────────────
// Single-pole exponential filter on current — mirrors the MATLAB-side
// firmware-matched IIR used for the disturbance-drift comparison.
float EKF::iir_update(float x_new)
{
    s_iir_mean_i = EKF_IIR_ALPHA * s_iir_mean_i + (1.0 - EKF_IIR_ALPHA) * x_new;
    return s_iir_mean_i;
}

// ── omega_postfilt_update ───────────────────────────────────────────────
// Low-pass smoothing on the EKF's own omega output — output-only, does
// not feed back into the filter state.
float EKF::omega_postfilt_update(float omega_new)
{
    s_iir_omega_filt = EKF_OMEGA_POSTFILT_ALPHA * s_iir_omega_filt + (1.0f - EKF_OMEGA_POSTFILT_ALPHA) * omega_new;
    return s_iir_omega_filt;
}

// ── detect_tick ───────────────────────────────────────────────────────────
// True if the raw tick count changed since the last sample.
bool EKF::detect_tick(int32_t ticks)
{
    bool fired = (ticks != s_last_ticks);
    s_last_ticks = ticks;
    return fired;
}

// ── ticks_to_rad ──────────────────────────────────────────────────────────
// Absolute position from raw encoder ticks.
float EKF::ticks_to_rad(int32_t ticks)
{
    return static_cast<float>(ticks) * EKF_TICKS_TO_RAD;
}

// ── compute_omega_dirty ───────────────────────────────────────────────────
// Causal, stateful tick-interval speed estimate — trusts a fresh tick,
// holds the last value otherwise rather than guessing.
float EKF::compute_omega_dirty(int32_t ticks)
{
    if (!s_omega_dirty_initialized)
    {
        s_omega_dirty_ticks_prev = ticks;
        s_omega_dirty_held = 0.0f;
        s_omega_dirty_samples_since_tick = 0;
        s_omega_dirty_initialized = true;
        return s_omega_dirty_held;
    }

    s_omega_dirty_samples_since_tick++;

    if (ticks != s_omega_dirty_ticks_prev)
    {
        float delta_t = static_cast<float>(s_omega_dirty_samples_since_tick) * EKF_TS;
        s_omega_dirty_held = EKF_TICKS_TO_RAD / delta_t;
        s_omega_dirty_samples_since_tick = 0;
        s_omega_dirty_ticks_prev = ticks;
    }

    return s_omega_dirty_held;
}

// ── compute_disturbance_clip ─────────────────────────────────────────────
// Clamps the disturbance estimate to a voltage-dependent threshold from
// the characterization sweep, so it can't absorb noise outside known
// model-offset bounds.
float EKF::compute_disturbance_clip(float V, float mean_i, float i_rk4)
{
    float V_c = fmax(s_V_offset_table[0], fmin(s_V_offset_table[11], fabs(V)));
    float offset_k = fabs(EKF_interp1(s_V_offset_table, s_offset_table, 12, V_c));

    float thresh_k;
    if (offset_k >= 0.06)
        thresh_k = 0.035;
    else if (offset_k >= 0.039)
        thresh_k = 0.042;
    else
        thresh_k = 0.0615;

    float drift = mean_i - i_rk4;
    return (fabs(drift) > thresh_k) ? fabs(drift) : 0.0;
}

// ── step ──────────────────────────────────────────────────────────────────
// One full EKF cycle — called once per control-loop tick.
const EKF_State& EKF::step(float u,
                           float i_meas,
                           int32_t ticks,
                           float omega_dirty)
{
    // ── 1. tick detection and theta ───────────────────────────────────────
    s_tick_fired = detect_tick(ticks);
    float theta_k = ticks_to_rad(ticks);

    float omega_dirty_k = compute_omega_dirty(ticks);

    // ── 2. IIR filter on current ──────────────────────────────────────────
    float mean_i_k = iir_update(i_meas);

    // ── 3. open-loop Euler step — produces i_rk4_k, omega_rk4_k ─────────
    float omega_rk4_k = s_x_rk4(0);
    float i_rk4_k = s_x_rk4(1);
    s_x_rk4 = EKF_euler_step(s_x_rk4, u, EKF_TS);

    // ── 4. adaptive Q and R ───────────────────────────────────────────────
    s_Q_k = EKF_get_Q(u);
    s_R_k = EKF_get_R(u, omega_rk4_k, s_tick_fired);

    // ── 5. measurement vector z = [theta, omega, i] ───────────────────────
    s_z_k(0) = theta_k;
    s_z_k(1) = omega_dirty_k;
    s_z_k(2) = i_meas;

    // ── 6. EKF predict ────────────────────────────────────────────────────
    EKF_PredictResult pred = EKF_predict(
        s_state.x_est, s_state.P_est,
        s_Q_k,
        u, i_rk4_k, omega_rk4_k,
        EKF_TS);

    s_x_pred = pred.x_pred;
    s_P_pred = pred.P_pred;

    // ── 7. EKF correct ────────────────────────────────────────────────────
    EKF_CorrectResult corr = EKF_correct(
        pred.x_pred, pred.P_pred,
        s_z_k, s_R_k);

    s_innov = corr.innov;
    s_K = corr.K;
    s_state.x_est = corr.x_est;
    s_state.P_est = corr.P_est;

    // separate smoothed output — does not feed back into EKF
    s_omega_smooth = omega_postfilt_update(s_state.x_est(1));

    // ── 8. disturbance clamp ──────────────────────────────────────────────
    float d_clip = compute_disturbance_clip(u, mean_i_k, i_rk4_k);
    float d = s_state.x_est(3);
    s_state.x_est(3) = fmax(fmin(d, d_clip), -d_clip);

    return s_state;
}