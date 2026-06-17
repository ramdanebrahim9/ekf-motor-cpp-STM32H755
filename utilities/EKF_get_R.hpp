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

#pragma once
#include <Eigen/Dense>
#include <cmath>
#include "EKF_utils.hpp"

Eigen::Matrix3f EKF_get_R(float V, float omega_rk4, bool tick_fired);