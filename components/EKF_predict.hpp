// ─────────────────────────────────────────────────────────────────────────────
// EKF_predict.cpp  —  OPTIMISED VERSION
//
// Key changes vs the matrix version:
//
//  1. No full Jacobian build — only F22 (the single nonlinear element of F that depends on the current state) is computed.
//     All other nonzero entries of F is computed directly from the Stribeck friction model. The rest of F
//     is constant and baked into the scalar equations below.
//
//  2. No F_d matrix — F_d = I + F*dt is never assembled. Instead, the
//     discretised elements are inlined as scalars (f11 = 1 + F22*dt, etc.)
//
//  3. P propagation via symbolic expansion — P_pred = F_d*P*F_d' + Q
//     was expanded symbolically in MATLAB Symbolic Toolbox, exploiting the
//     sparsity of F_d (only 5 nonzero off-diagonal entries). The result is
//     10 scalar equations for the upper triangle of P_pred, with intermediate
//     sigma variables (s1–s5) to avoid redundant multiplications.
//
//  4. Symmetry restored via triangularView — no aliasing, no temp matrix.
//
// Performance:
//      Non-optimal (F_d * P * F_d') : ~26µs  (steady state, CM7 @ 400Mhz)
//      This version (scalar expand)  : ~13µs  (steady state, CM7 @ 400MHz)
//      Gain                          : -50%  —  13µs saved per EKF step
// ─────────────────────────────────────────────────────────────────────────────

// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once
#include <Eigen/Dense>

struct EKF_PredictResult
{
    Eigen::Vector4f x_pred;
    Eigen::Matrix4f P_pred;
};

EKF_PredictResult EKF_predict(const Eigen::Vector4f& x,
                              const Eigen::Matrix4f& P,
                              const Eigen::Matrix4f& Q,
                              float V,
                              float i_rk4_k,
                              float omega_rk4_k,
                              float dt);