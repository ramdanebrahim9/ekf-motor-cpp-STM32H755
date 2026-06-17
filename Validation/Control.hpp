#pragma once

#ifdef __cplusplus
extern "C"
{
#endif

    void control_loop_step(void); // Main control loop step function (to be called from TIMER1 interrupt)

#ifdef __cplusplus
}
#endif