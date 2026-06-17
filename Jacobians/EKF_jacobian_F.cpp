// ── PROCESS JACOBIAN — F ─────────────────────────────────────────────────
// df/dx — mostly constant; F22 (friction term) is the only entry that
// depends on the state, recomputed every step from omega. Verified
// symbolically against the true derivative of the nonlinear ODE.
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#include "EKF_jacobian_F.hpp"

Eigen::Matrix4f EKF_jacobian_F(const Eigen::Vector4f& x)
{
    static constexpr float R_m = 1.438907;
    static constexpr float L_m = 0.415e-3;
    static constexpr float BJ = 6.895330;
    static constexpr float tcJ = 117.827967;
    static constexpr float tsJ = 104.736000;
    static constexpr float ws = 5.0;
    static constexpr float eps_s = 0.5;
    static constexpr float tau_d = 0.1;

    const float omega = x(1);
    const float sig1 = std::exp(-(omega * omega) / (ws * ws));
    const float tanh_w = std::tanh(omega / eps_s);

    const float F22 = ((tcJ - sig1 * (tcJ - tsJ)) * (tanh_w * tanh_w - 1.0)) / eps_s - BJ - (2.0 * omega * tanh_w * sig1 * (tcJ - tsJ)) / (ws * ws);

    Eigen::Matrix4f F = Eigen::Matrix4f::Zero();
    F(0, 1) = 1.0;
    F(1, 1) = F22;
    F(2, 2) = -R_m / L_m;
    F(2, 3) = 1.0 / L_m;
    F(3, 3) = -1.0 / tau_d;

    return F;
}