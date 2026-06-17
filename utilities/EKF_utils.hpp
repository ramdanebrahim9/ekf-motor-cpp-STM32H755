// ── EKF UTILS ────────────────────────────────────────────────────────────
// fast_tanh_eps / fast_gauss_ws: clamp approximations of tanh/exp for the
// Stribeck friction term — no transcendental hardware unit on CM7, so both
// just return the saturated constant outside a narrow window near zero.
//
// EKF_interp1: generic linear interpolation, used by the adaptive Q/R
// lookup tables (scheduled on V / omega).
//
// Full derivation, benchmarks, and MATLAB-side validation:
// https://github.com/ramdanebrahim9/ekf-motor-sysid

#pragma once

static inline float fast_tanh_eps(float omega, float eps_s)
{
    float x = omega / eps_s;
    if (x > 4.0f)
        return 1.0f;
    if (x < -4.0f)
        return -1.0f;
    return std::tanh(x);
}

static inline float fast_gauss_ws(float omega, float ws)
{
    float r2 = (omega / ws) * (omega / ws);
    if (r2 > 25.0f)
        return 0.0f;
    return std::exp(-r2);
}

static inline float EKF_interp1(const float* x_table,
                                const float* y_table,
                                int len,
                                float x_query)
{
    if (x_query <= x_table[0])
        return y_table[0];
    if (x_query >= x_table[len - 1])
        return y_table[len - 1];

    for (int i = 0; i < len - 1; i++)
    {
        if (x_query <= x_table[i + 1])
        {
            float t = (x_query - x_table[i]) / (x_table[i + 1] - x_table[i]);
            return y_table[i] + t * (y_table[i + 1] - y_table[i]);
        }
    }
    return y_table[len - 1];
}