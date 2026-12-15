#include "Wave_Reconstruct.h"
#include "LCD.h"
#include <math.h>
#include <string.h>

/*
 ******************************************************************************
 * @file    Wave_Reconstruct.c
 * @brief   G题 1周期 / 3周期 FFT 参数化时域波形显示
 *
 * 重构公式：
 *   u(t) = sum[A_k * sin(2*pi*f_k*t + phase_k)]
 *
 * 本模块只负责画波形，不参与任何数值计算与校准。
 ******************************************************************************
 */

#define WAVE_PI 3.14159265358979323846f

extern volatile uint8_t g_stop_request;

/* 上电默认关闭，保持当前工程原来的波形行为；按 one/three 后才启用。 */
static uint8_t g_wave_reconstruct_enabled = 0U;
static uint8_t g_display_cycles = 1U;

static float g_wave_mv[WAVE_RECONSTRUCT_POINT_COUNT];
static uint8_t g_wave_display[WAVE_RECONSTRUCT_POINT_COUNT];

void Wave_Reconstruct_Init(void)
{
    g_wave_reconstruct_enabled = 0U;
    g_display_cycles = 1U;
    memset(g_wave_mv, 0, sizeof(g_wave_mv));
    memset(g_wave_display, 0, sizeof(g_wave_display));
}

void Wave_Reconstruct_SetCycles(uint8_t cycles)
{
    if ((cycles == 1U) || (cycles == 3U))
    {
        g_display_cycles = cycles;
        g_wave_reconstruct_enabled = 1U;
    }
}

uint8_t Wave_Reconstruct_IsEnabled(void)
{
    return g_wave_reconstruct_enabled;
}

uint8_t Wave_Reconstruct_Show(const FFT_AnalysisResult *result)
{
    uint16_t i;
    uint8_t component_index;
    float max_abs = 0.0f;
    float center;
    float half_span;

    if ((result == 0) ||
        (result->valid == 0U) ||
        (result->component_count == 0U) ||
        (result->fundamental_hz <= 0.0f))
    {
        return 0U;
    }

    /*
     * 固定用 800 个显示点：
     * one   -> 恰好 1 个基波完整周期
     * three -> 恰好 3 个基波完整周期
     */
    for (i = 0U; i < WAVE_RECONSTRUCT_POINT_COUNT; i++)
    {
        float time_s =
            (float)g_display_cycles * (float)i /
            ((float)WAVE_RECONSTRUCT_POINT_COUNT *
             result->fundamental_hz);

        float value_mv = 0.0f;

        for (component_index = 0U;
             component_index < result->component_count;
             component_index++)
        {
            const FFT_Component *component =
                &result->component[component_index];

            float angle =
                2.0f * WAVE_PI *
                component->frequency_hz *
                time_s +
                component->phase_rad;

            value_mv += component->amplitude_mv * sinf(angle);
        }

        g_wave_mv[i] = value_mv;

        if (fabsf(value_mv) > max_abs)
        {
            max_abs = fabsf(value_mv);
        }
    }

    /*
     * 只归一化串口屏上的纵向显示高度。
     * 绝不回写或修改 FFT 的频率、幅值、Urms、Upp 数值。
     */
    center =
        ((float)WAVE_RECONSTRUCT_MIN_VALUE +
         (float)WAVE_RECONSTRUCT_MAX_VALUE) * 0.5f;

    half_span =
        ((float)WAVE_RECONSTRUCT_MAX_VALUE -
         (float)WAVE_RECONSTRUCT_MIN_VALUE) * 0.5f;

    if (max_abs < 0.0001f)
    {
        max_abs = 1.0f;
    }

    for (i = 0U; i < WAVE_RECONSTRUCT_POINT_COUNT; i++)
    {
        float display_value =
            center +
            g_wave_mv[i] / max_abs * half_span;

        if (display_value < (float)WAVE_RECONSTRUCT_MIN_VALUE)
        {
            display_value = (float)WAVE_RECONSTRUCT_MIN_VALUE;
        }
        else if (display_value > (float)WAVE_RECONSTRUCT_MAX_VALUE)
        {
            display_value = (float)WAVE_RECONSTRUCT_MAX_VALUE;
        }

        g_wave_display[i] = (uint8_t)(display_value + 0.5f);
    }

    /*
     * 当前 LCD.h 中 S0_ID=9，实际对应 HMI 的 s1 / ID=9 下方时域波形区。
     * 底层 HMI_send_wave() 完全沿用现有代码。
     */
    HMI_clear_wave(S0_ID, 0);

    for (i = 0U; i < WAVE_RECONSTRUCT_POINT_COUNT; i++)
    {
        if (g_stop_request != 0U)
        {
            return 0U;
        }

        HMI_send_wave(S0_ID, 0, g_wave_display[i]);
    }

    return 1U;
}
