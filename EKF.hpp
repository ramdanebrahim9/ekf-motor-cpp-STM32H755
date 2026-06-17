#pragma once
#include <Eigen/Dense>
#include "EKF_predict.hpp"
#include "EKF_correct.hpp"
#include "EKF_get_Q.hpp"
#include "EKF_get_R.hpp"
#include "EKF_euler_step.hpp"
#include "EKF_jacobian_F.hpp"
#include "EKF_jacobian_H.hpp"

// ── EKF.hpp ──────────────────────────────────────────────────────────────
// Embedded EKF interface — static class, no instances. Declares the
// 4-state augmented filter state [theta, omega, i, d], the per-step debug
// snapshots, and the constants/lookup tables the predict/correct/clamp
// logic in EKF.cpp depends on.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

// ── constants ─────────────────────────────────────────────────────────────
// NOTE: EKF_TICKS_TO_RAD assumes 64 PPR — update ENCODER_RES if the
// encoder is swapped for a higher-resolution one.
static constexpr float ENCODER_RES = 64.0; // encoder resolution in PPR
static constexpr float EKF_TICKS_TO_RAD = (2.0 * M_PI) / (ENCODER_RES * 13.7335);
static constexpr float EKF_TS = 50e-6f; // sample time from Macros

// ── IIR low-pass: fc = 200 Hz ─────────────────────────────────────────────
// alpha = exp(-2*pi*fc*Ts) — changes EKF_IIR_FC or EKF_TS updates alpha
static constexpr float EKF_IIR_FC = 200.0f;          // i_mean filter cutoff freq
static constexpr float EKF_OMEGA_POSTFILT_FC = 8.5f; // omega post-filter cutoff freq

static const float EKF_IIR_ALPHA = std::exp(-2.0f * static_cast<float>(M_PI) * EKF_IIR_FC * EKF_TS);
static const float EKF_OMEGA_POSTFILT_ALPHA = std::exp(-2.0f * static_cast<float>(M_PI) * EKF_OMEGA_POSTFILT_FC * EKF_TS);

// ── state struct ──────────────────────────────────────────────────────────
struct EKF_State
{
    Eigen::Vector4f x_est; // [theta, omega, i, d]
    Eigen::Matrix4f P_est;
};

// ── initial conditions (optional) ─────────────────────────────────────────
struct EKF_InitParams
{
    float tick_0 = 0;
    float theta_0 = 0.0;
    float omega_0 = 0.0;
    float i_0 = 0.0;
    float d_0 = 0.0;
};

// ── EKF class ─────────────────────────────────────────────────────────────
class EKF
{
  public:
    // ── init ──────────────────────────────────────────────────────────────
    static void init();
    static void init(const EKF_InitParams& ic);

    // ── main step — call once per control loop ────────────────────────────
    static const EKF_State& step(float u,
                                 float i_meas,
                                 int32_t ticks,
                                 float omega_dirty);

    // ── getters ───────────────────────────────────────────────────────────
    static const EKF_State& getState()
    {
        return s_state;
    }
    static const Eigen::Vector2d& getRK4State()
    {
        return s_x_rk4;
    }

    // ── filter state ──────────────────────────────────────────────────────
    static EKF_State s_state;

    // ── open-loop euler model state [omega, i] ────────────────────────────
    static Eigen::Vector2d s_x_rk4;

    // ── tick tracking ─────────────────────────────────────────────────────
    static int32_t s_last_ticks;

    // ── omega_dirty tracking (persistent state for compute_omega_dirty) ───
    static int32_t s_omega_dirty_ticks_prev;
    static int32_t s_omega_dirty_samples_since_tick;
    static float s_omega_dirty_held;
    static bool s_omega_dirty_initialized;

    // ── IIR filter state for mean_I (disturbance clamp) ──────────────────
    static float s_iir_mean_i;
    // ── IIR filter state for omega post-filter ─────────────────────────────
    static float s_iir_omega_filt;

    // ── disturbance offset tables ─────────────────────────────────────────
    static const float s_V_offset_table[12];
    static const float s_offset_table[12];

    // ── debug snapshots (written each step) ───────────────────────────────
    static bool s_tick_fired;
    static Eigen::Matrix4f s_Q_k;
    static Eigen::Matrix3f s_R_k;
    static Eigen::Vector3f s_z_k;
    static Eigen::Matrix4f s_F_k;            // process Jacobian
    static Eigen::Matrix<float, 3, 4> s_H_k; // measurement Jacobian
    static Eigen::Vector4f s_x_pred;
    static Eigen::Matrix4f s_P_pred;
    static Eigen::Vector3f s_innov;
    static Eigen::Matrix<float, 4, 3> s_K;

    static float s_omega_smooth;

    // ── internal helpers ──────────────────────────────────────────────────
    static float iir_update(float x_new);
    static float omega_postfilt_update(float omega_new);
    static bool detect_tick(int32_t ticks);
    static float ticks_to_rad(int32_t ticks);
    static float compute_disturbance_clip(float V, float mean_i, float i_rk4);
    static float compute_omega_dirty(int32_t ticks);
};

// ── debug print utility ───────────────────────────────────────────────────
template <typename Derived>
void printMatrix(const Eigen::MatrixBase<Derived>& mat, const char* name)
{
    printf("%s:\n\r", name);
    for (int i = 0; i < mat.rows(); i++)
    {
        for (int j = 0; j < mat.cols(); j++)
            printf("%.10e ", (float)mat(i, j));
        printf("\n\r");
    }
    printf("\n\r");
}