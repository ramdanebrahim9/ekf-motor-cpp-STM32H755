// ── EULER STEP — DISCRETIZATION ─────────────────────────────────────────
// Forward-Euler discretization, one ODE call instead of RK4's four.
//
//   x_next = x + dt * f(x, V)
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_euler_step.hpp"
#include "EKF_motor_ode.hpp"

Eigen::Vector2d EKF_euler_step(const Eigen::Vector2d& x, float V, float dt)
{
    Eigen::Vector2d k1 = EKF_motor_ode(x, V);
    return x + dt * k1;
}