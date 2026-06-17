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

#pragma once
#include <Eigen/Dense>
#include <cmath>
#include "EKF_utils.hpp"

Eigen::Matrix4f EKF_get_Q(float V);