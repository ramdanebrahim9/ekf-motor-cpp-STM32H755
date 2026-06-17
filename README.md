# EKF State Estimator for DC Motor — C++ / STM32H755 (CM7 @ 400MHz)

This is the embedded C++ port of a 4-state augmented EKF (`theta, omega, i, d`) for a brushed DC motor, running on the Cortex-M7 core of an STM32H755 at 400MHz inside a 20kHz real-time control loop. It's the companion repo to [ekf-motor-sysid](https://github.com/ramdanebrahim9/ekf-motor-sysid) (MATLAB), where the math is derived, the UKF→EKF decision is explained, and every optimization below is benchmarked and symbolically verified. This README is just the C++ side: how it's structured and what's different about running it on hardware.

## Quick recap

I moved off a UKF (160µs/step, 9 ODE calls per sigma-point set) to an EKF (65µs/step vanilla) because the control loop budget is 50µs and no amount of micro-optimizing 9 ODE calls was going to close that gap. From there, four targeted optimizations took the EKF from 65µs down to 24µs: a scalar-expanded covariance propagation instead of the full `F_d·P·F_d'` matmul, exploiting the measurement model's `H = [I₃ | 0]` structure to skip real matrix multiplies, dropping the Joseph-form covariance update for the simple form, and replacing the friction model's tanh/exp calls with a fast clamp approximation (no hardware transcendental unit on the M7). Full reasoning and numbers for each step are in the MATLAB repo — this repo is where they actually got implemented and timed on real silicon.

## C++ / embedded specifics

Everything runs on fixed-size Eigen types — `Vector4f`, `Matrix4f`, `Matrix<float,3,4>`, and so on — no dynamic allocation, no heap, anywhere in the filter. The `EKF` class itself is static: no instances, no constructors, just static state and a `step()` you call once per control tick. That's deliberate for an RTOS-less real-time loop where allocation jitter isn't acceptable.

Each optimized component (predict, correct) keeps its non-optimal/textbook version sitting right next to it in the same folder, not deleted — same interface, same call signature, so it's a drop-in swap if I ever need to fall back or re-verify against the reference math.

## Repo structure

| Folder | Contents |
|---|---|
| `Jacobians/` | `EKF_jacobian_F` / `EKF_jacobian_H` — process and measurement Jacobians |
| `Models/` | The nonlinear motor ODEs (2-state and 4-state augmented) and their Euler-step discretization wrappers |
| `components/` | `EKF_predict` / `EKF_correct`, optimized versions plus their non-optimal counterparts kept for reference |
| `utilities/` | `EKF_get_Q` / `EKF_get_R` (adaptive noise scheduling), `EKF_utils` (fast tanh/exp clamp, linear interpolation) |
| `Validation/` | Real bench data baked into flash (`estimator_data`) plus the control loop driver used to replay it — validates the on-chip EKF computation without a motor or sensors plugged in |
| `EKF.hpp` / `EKF.cpp` | Top-level driver class — wraps predict/correct, tick decoding, IIR filters, and the disturbance clamp into one `step()` call |

For the why behind any of this — UKF vs EKF, the friction model, the noise scheduling, the symbolic verification — see [ekf-motor-sysid](https://github.com/ramdanebrahim9/ekf-motor-sysid).
