#include <cstdint>
#include "Control.hpp"
#include "stm32h7xx_nucleo.h"
#include "buffer_handler.hpp"
#include "pwm_engine.hpp"
#include "current.hpp"
#include "Encoder.hpp"
#include "Macros.hpp"
#include "estimator_data.hpp"
#include "EKF.hpp"

#include <array>

extern "C"
{
#include "file.h"
}

#define TAG "Control"

extern uint32_t SystemCoreClock;
extern CurrentSensor current;
extern Encoder encoder;

uint32_t Tst_ticks[Tst_smpls] = {};
volatile uint32_t last_dwt = 0;
static volatile uint32_t ctr_cntrl_loop = 0;

void control_loop_step(void)
{
    if (ctr_cntrl_loop >= ESTIMATOR_N)
        return;

    const estimator_sample_t& sample = estimator_data[ctr_cntrl_loop];
    ctr_cntrl_loop++;

    // ── measure EKF step ──────────────────────────────────────────────────
    uint32_t t0 = DWT->CYCCNT;

    const EKF_State& est = EKF::step(
        static_cast<double>(sample.u),
        static_cast<double>(sample.i),
        sample.theta_ticks,
        static_cast<double>(sample.omega_dirty));

    uint32_t t1 = DWT->CYCCNT;
    asm volatile("" : : "r"(&est) : "memory");

    // ── log timing ────────────────────────────────────────────────────────
    if (ctr_cntrl_loop < Tst_smpls)
        Tst_ticks[ctr_cntrl_loop] = t1 - t0;

    // default Log : no modification
    // ── fill buffer ───────────────────────────────────────────────────────
    auto data_k = BUFFER_HANDLER::Sample_Data{
        .u = sample.u,
        .current = sample.i,
        .ticks = sample.theta_ticks,
        .estimated_current = static_cast<float>(est.x_est(2)),
        .estimated_speed = EKF::s_omega_smooth,
        .estimated_position = static_cast<float>(est.x_est(0)),
        .estimated_disturbance = static_cast<float>(est.x_est(3)),
    };

    BUFFER_HANDLER::FillBuffer(data_k);
}