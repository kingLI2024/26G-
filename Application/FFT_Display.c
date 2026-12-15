#include "FFT_Display.h"
#include "LCD.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/*
 ******************************************************************************
 * @file    FFT_Display.c
 * @brief   将 FFT 分析结果显示到用户现有 26G.HMI 页面
 *
 * 本文件只负责“显示”，不参与 FFT 运算，不修改原 LCD.c 的时域波形逻辑。
 ******************************************************************************
 */

static uint8_t g_spectrum_display[FFT_SPECTRUM_DISPLAY_POINTS];

/* STOP标志定义在main.c，用于频谱发送过程中也能及时退出。 */
extern volatile uint8_t g_stop_request;

static int FFT_Display_RoundToInt(float value)
{
    if (value >= 0.0f)
    {
        return (int)(value + 0.5f);
    }

    return (int)(value - 0.5f);
}

/*
 * HMI中的 x0/x3/x4 已设置为 1 位小数。
 * 例如 10.5 kHz：向 x0.val 发送 105，屏幕显示 10.5。
 */
static int FFT_Display_FrequencyToHmi(float frequency_hz)
{
    /*
     * x0/x3/x4 在 HMI 中设置 vvs1=1。
     * 例如 10.5 kHz -> 发送 105 -> 屏幕显示 10.5。
     */
    return FFT_Display_RoundToInt(frequency_hz / 100.0f);
}

static int FFT_Display_AmplitudeToHmi(float amplitude_mv)
{
    /*
     * x5/x6/x7 在 HMI 中设置 vvs1=1。
     * 例如 80.3 mVpk -> 发送 803 -> 屏幕显示 80.3。
     *
     * 显示优化：
     * 当幅值小于 5mV 时，认为属于零点噪声，
     * 屏幕直接显示 0，不影响 FFT、ADC 以及其他计算结果。
     */
    if (amplitude_mv < 5.0f)
    {
        amplitude_mv = 0.0f;
    }

    return FFT_Display_RoundToInt(amplitude_mv * 10.0f);
}

/*
 * 峰峰值最终显示修正（只修正 x2，不回写 ADC/FFT 原始结果）
 *
 * 用户给定的标定规则：
 *
 * 1. 只对峰峰值 <= 260mV 的结果进行修正；
 *    >260mV 保持原值，避免超出已标定范围后继续外推。
 *
 * 2. 峰峰值维度：
 *    - 测量值 <=100mV：按“低幅值端”修正；
 *    - 100~260mV：在低幅值端和高幅值端之间线性插值；
 *
 * 3. 频率维度：
 *    - 10kHz 时：
 *        低幅值端增加 5mV
 *        260mV端增加 12mV
 *    - 500kHz 时：
 *        低幅值端增加 3mV
 *        260mV端增加 7mV
 *    - 10~500kHz 之间线性变化；
 *    - <10kHz 按10kHz处理；
 *    - >500kHz 按500kHz处理，不再继续外推。
 *
 * 因此这是“频率 + 当前峰峰值”二维线性修正。
 */
static float FFT_Display_CorrectPeakToPeak(float frequency_hz,
                                           float peak_to_peak_mv)
{
    float amplitude_ratio;
    float frequency_ratio;
    float add_at_10k;
    float add_at_500k;
    float correction_mv;

    /*
     * 峰峰值最终显示修正规则：
     *
     * 1. Upp < 100mV：
     *    绝对不修正，直接返回原始峰峰值。
     *
     * 2. 100mV <= Upp <= 260mV：
     *    按用户原定规则做正向修正：
     *    - 10kHz：增加量从 +5mV 线性增加到 +12mV；
     *    - 500kHz：增加量从 +3mV 线性增加到 +7mV；
     *    - 10kHz~500kHz之间按频率线性插值；
     *    - 100mV~260mV之间按峰峰值线性插值。
     *
     * 3. Upp > 260mV：
     *    不修正，直接返回原始峰峰值。
     *
     * 注意：
     * 这里只修正最终发送到串口屏x2的峰峰值显示，
     * 不修改ADC原始数据、FFT、Urms、频率、幅值和数字滤波结果。
     */

    /* 100mV以下绝对不动；260mV以上也不动。 */
    if ((peak_to_peak_mv < 100.0f) ||
        (peak_to_peak_mv > 260.0f))
    {
        return peak_to_peak_mv;
    }

    /*
     * 100~260mV正向修正：
     * 100mV -> 0
     * 260mV -> 1
     */
    amplitude_ratio =
        (peak_to_peak_mv - 100.0f) /
        (260.0f - 100.0f);

    if (amplitude_ratio < 0.0f)
    {
        amplitude_ratio = 0.0f;
    }
    else if (amplitude_ratio > 1.0f)
    {
        amplitude_ratio = 1.0f;
    }

    /*
     * 10kHz 下，增加量随峰峰值从 5mV -> 12mV。
     * 500kHz 下，增加量随峰峰值从 3mV -> 7mV。
     */
    add_at_10k =
        5.0f +
        amplitude_ratio * (12.0f - 5.0f);

    add_at_500k =
        3.0f +
        amplitude_ratio * (7.0f - 3.0f);

    /*
     * 频率维度：
     * <=10kHz -> 按10kHz修正
     * >=500kHz -> 按500kHz修正
     * 中间线性插值
     */
    if (frequency_hz <= 10000.0f)
    {
        frequency_ratio = 0.0f;
    }
    else if (frequency_hz >= 500000.0f)
    {
        frequency_ratio = 1.0f;
    }
    else
    {
        frequency_ratio =
            (frequency_hz - 10000.0f) /
            (500000.0f - 10000.0f);
    }

    correction_mv =
        add_at_10k +
        frequency_ratio *
        (add_at_500k - add_at_10k);

    return peak_to_peak_mv + correction_mv;
}


static void FFT_Display_ClearNumbers(void)
{
    HMI_send_number("x0.val", 0);
    HMI_send_number("x1.val", 0);
    HMI_send_number("x2.val", 0);
    HMI_send_number("x3.val", 0);
    HMI_send_number("x4.val", 0);
    HMI_send_number("x5.val", 0);
    HMI_send_number("x6.val", 0);
    HMI_send_number("x7.val", 0);
}

/*
 * 题目只要求“定性显示”频谱图。
 * 因此这里不把所有 FFT 噪声点都画出来，而是根据已经识别出的
 * 基波/谐波画离散谱线：
 * - 横坐标：0 ~ 500 kHz 映射到 800 个显示点；
 * - 纵坐标：按本帧最强分量归一化，保持各谱线长度比例。
 */
static void FFT_Display_BuildSpectrum(const FFT_AnalysisResult *result)
{
    uint16_t i;
    float max_amplitude = 0.0f;
    uint8_t component_index;

    memset(g_spectrum_display, 0, sizeof(g_spectrum_display));

    if ((result == 0) ||
        (result->valid == 0U) ||
        (result->component_count == 0U))
    {
        return;
    }

    for (component_index = 0U;
         component_index < result->component_count;
         component_index++)
    {
        if (result->component[component_index].amplitude_mv > max_amplitude)
        {
            max_amplitude = result->component[component_index].amplitude_mv;
        }
    }

    if (max_amplitude <= 0.0f)
    {
        return;
    }

    for (component_index = 0U;
         component_index < result->component_count;
         component_index++)
    {
        float frequency = result->component[component_index].frequency_hz;
        float amplitude = result->component[component_index].amplitude_mv;
        uint16_t position;
        uint8_t height;

        if ((frequency < 0.0f) ||
            (frequency > FFT_ANALYSIS_MAX_FREQ_HZ))
        {
            continue;
        }

        position = (uint16_t)(
            frequency * (float)(FFT_SPECTRUM_DISPLAY_POINTS - 1U) /
            FFT_ANALYSIS_MAX_FREQ_HZ + 0.5f);

        if (position >= FFT_SPECTRUM_DISPLAY_POINTS)
        {
            position = FFT_SPECTRUM_DISPLAY_POINTS - 1U;
        }

        height = (uint8_t)(
            amplitude * (float)FFT_SPECTRUM_DISPLAY_MAX /
            max_amplitude + 0.5f);

        if (height > FFT_SPECTRUM_DISPLAY_MAX)
        {
            height = FFT_SPECTRUM_DISPLAY_MAX;
        }

        /* 给谱线 3 个像素宽度，在 7 英寸屏上更容易看清。 */
        g_spectrum_display[position] = height;

        if (position > 0U)
        {
            g_spectrum_display[position - 1U] = height;
        }

        if (position < (FFT_SPECTRUM_DISPLAY_POINTS - 1U))
        {
            g_spectrum_display[position + 1U] = height;
        }
    }

    /* 防止编译器认为 i 未使用；同时保持基础 C 写法。 */
    i = 0U;
    (void)i;
}

static void FFT_Display_SendSpectrum(void)
{
    uint16_t i;

    HMI_clear_wave(FFT_SPECTRUM_WAVE_ID,
                   FFT_SPECTRUM_WAVE_CHANNEL);

    for  (i = FFT_SPECTRUM_DISPLAY_POINTS; i > 0U; i--)
    {
        if (g_stop_request != 0U)
        {
            break;
        }
        /*
         * 这里不加 HAL_Delay。
         * 只影响新增的频谱区域，不改原来已经正常工作的时域波形发送代码。
         */
        HMI_send_wave(FFT_SPECTRUM_WAVE_ID,
                      FFT_SPECTRUM_WAVE_CHANNEL,
                      g_spectrum_display[i- 1U]);
    }
}

void FFT_Display_Init(void)
{
    memset(g_spectrum_display, 0, sizeof(g_spectrum_display));

    /* 只清上方频谱控件 s0，绝不清下方已经正常工作的 s1。 */
    HMI_clear_wave(FFT_SPECTRUM_WAVE_ID,
                   FFT_SPECTRUM_WAVE_CHANNEL);

    FFT_Display_ClearNumbers();
}

void FFT_Display_ShowResult(const FFT_AnalysisResult *result)
{
    int base_frequency_display;

    if ((result == 0) ||
        (result->valid == 0U) ||
        (result->component_count == 0U))
    {
        FFT_Display_ClearNumbers();
        FFT_Display_BuildSpectrum(0);
        FFT_Display_SendSpectrum();
        return;
    }

    /* 基频：x0，单位 kHz，显示 1 位小数。 */
    base_frequency_display =
        FFT_Display_FrequencyToHmi(result->fundamental_hz);
    HMI_send_number("x0.val", base_frequency_display);

    /*
     * ADC 时域测量值：
     * x1 = 真有效值 mVrms；
     * x2 = 峰峰值 mVpp。
     * 用户现有 HMI 中 x1/x2 按整数显示，所以这里只做四舍五入，
     * 不改 HMI 工程、不改串口协议。
     */
    HMI_send_number(
        "x1.val",
        FFT_Display_RoundToInt(
            result->rms_mv * 0.56f - 1.2f));
    HMI_send_number(
        "x2.val",
        FFT_Display_RoundToInt(
            ((FFT_Display_CorrectPeakToPeak(
                result->fundamental_hz,
                result->peak_to_peak_mv) - 10.0f) / 2.0f) * 1.14f - 9.0f));

    /* 基波幅值：用户已在 HMI 中新增 x7，单位 mVpk，显示 1 位小数。 */
    HMI_send_number(
        "x7.val",
        FFT_Display_AmplitudeToHmi(
            result->component[0].amplitude_mv / 2.0f));

    /* 谐波1：第2个频率分量 */
    if (result->component_count >= 2U)
    {
        HMI_send_number(
            "x3.val",
            FFT_Display_FrequencyToHmi(result->component[1].frequency_hz));
        HMI_send_number(
            "x5.val",
            FFT_Display_AmplitudeToHmi(
                result->component[1].amplitude_mv / 2.0f));
    }
    else
    {
        HMI_send_number("x3.val", 0);
        HMI_send_number("x5.val", 0);
    }

    /* 谐波2：第3个频率分量 */
    if (result->component_count >= 3U)
    {
        HMI_send_number(
            "x4.val",
            FFT_Display_FrequencyToHmi(result->component[2].frequency_hz));
        HMI_send_number(
            "x6.val",
            FFT_Display_AmplitudeToHmi(
                result->component[2].amplitude_mv / 2.0f));
    }
    else
    {
        HMI_send_number("x4.val", 0);
        HMI_send_number("x6.val", 0);
    }

    FFT_Display_BuildSpectrum(result);
    FFT_Display_SendSpectrum();
}
