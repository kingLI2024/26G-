#include "Digital_Interference_Filter.h"

#include <math.h>
#include <string.h>

/*
 ******************************************************************************
 * @file    Digital_Interference_Filter.c
 * @brief   双采样率 + 频谱稳定性判别 + 联合最小二乘单频抵消
 *
 * 为什么不是普通 FIR 低通：
 * 当前 Fs=1.4MSPS 时，1MHz 干扰会混叠到 |1.0M-1.4M|=400kHz，
 * 已经落进题目的 10~500kHz 有效频带。ADC 采完以后，普通数字低通已经无法
 * 判断“400kHz 是真实信号还是 1MHz 混叠”。
 *
 * 因此本模块采用双采样率：
 *   Fs1 = 1.400000MHz
 *   Fs2 = 1.217391MHz
 *
 * 真正低于500kHz的被测分量，在两个采样率下频率不变；
 * 高频干扰混叠频率通常发生明显移动。
 *
 * 找到干扰后，不做会破坏500kHz边缘幅值的低通，而是：
 *   y[n] = DC + 被测正弦分量 + 干扰正弦分量
 * 对全部分量做一次联合最小二乘，只从原始 Fs1 帧中减去干扰项。
 *
 * 这样做的优点：
 * 1. 对 10~500kHz 被测分量基本没有通带衰减；
 * 2. 不需要更改原 FFT 的幅值修正系数；
 * 3. 处理后的数据仍然是原来的 1.4MSPS，可以直接送回旧 FFT；
 * 4. 4096点、最多4个正弦（3个被测+1个干扰），F407浮点性能足够。
 *
 * 局限：
 * 如果某次干扰在 Fs1 下恰好与真实被测分量完全重合，
 * 这一帧中两个同频正弦数学上不可唯一分离。本模块会尽量给出
 * DIF_STATUS_ALIAS_COLLISION，而不是伪造“滤干净”的结果。
 ******************************************************************************
 */

#define DIF_PI                            3.14159265358979323846f
#define DIF_HALF_COUNT                    (DIF_POINT_COUNT / 2U)

#define DIF_MAX_PEAKS                     12U
#define DIF_PEAK_GUARD_BINS               5U

/*
 * 峰值门限采用“相对 + 绝对”双门限。
 * 这里工作在 ADC 码值幅度域，不依赖前端增益。
 */
#define DIF_MIN_RELATIVE_PEAK_RATIO       0.010f
#define DIF_MIN_ABSOLUTE_PEAK_CODE        1.5f

/* 两采样率稳定峰匹配容差。 */
#define DIF_STABLE_MATCH_MIN_HZ           1200.0f

/* 谐波关系容差，沿用当前FFT工程的大约3.5%量级。 */
#define DIF_HARMONIC_RATIO_TOLERANCE      0.035f
#define DIF_MAX_HARMONIC_ORDER            50U

/* 干扰搜索允许接近直流，但避开极低频漂移。 */
#define DIF_ALIAS_SEARCH_MIN_HZ           2000.0f

/*
 * 第三问干扰原频率 fJ >= 1MHz。
 * 为了防止把普通稳定杂散误当干扰，这里不再只看“未选中峰”，
 * 而是验证两个采样率下的移动峰是否能由同一个 >=1MHz 模拟频率折叠得到。
 */
#define DIF_INTERFERENCE_MIN_ORIGINAL_HZ  1000000.0f
#define DIF_ALIAS_HYPOTHESIS_MAX_ORDER    24U
#define DIF_ALIAS_PAIR_TOLERANCE_MIN_HZ   2500.0f

#define DIF_TWIDDLE_RENORMALIZE_STEP      128U
#define DIF_OSC_RENORMALIZE_STEP          256U

/* 联合拟合：DC + 2*(最多3个被测 + 1个干扰) = 最多9个未知数。 */
#define DIF_MAX_FIT_TONES                 4U
#define DIF_MAX_FIT_DIMENSION             9U

typedef struct
{
    uint16_t bin;
    float frequency_hz;
    float amplitude_code;
} DIF_Peak;

typedef struct
{
    uint8_t primary_index;
    uint8_t secondary_index;
    float frequency_hz;
    float amplitude_code;
} DIF_StablePeak;

/*
 * 为节省 STM32F407 普通 SRAM：
 * - 不再保存4096点Hann窗；
 * - 不保存2049点幅度谱；
 * - 只保存复数FFT工作区和一帧主采样原始数据。
 *
 * 内存约：
 * real 4096*4 = 16KB
 * imag 4096*4 = 16KB
 * primary 4096*2 = 8KB
 * 合计约40KB。
 */
/*
 * STM32F407 自带 64KB CCM RAM（0x10000000~0x1000FFFF）。
 * 这三块工作区只由 CPU 访问，不参与 DMA，放在 CCM 最合适。
 *
 * 这样不需要搬动或修改旧工程 FFT / ADC / LCD 的任何已有数组。
 * 用户当前工程使用 Keil ARMCC5：
 *   real     16KB -> 0x10000000
 *   imag     16KB -> 0x10004000
 *   primary   8KB -> 0x10008000
 * 总计约40KB，CCM仍留约24KB余量。
 */
#if defined(__CC_ARM)
static float g_fft_real[DIF_POINT_COUNT]
    __attribute__((at(0x10000000)));
static float g_fft_imag[DIF_POINT_COUNT]
    __attribute__((at(0x10004000)));
static uint16_t g_primary_frame[DIF_POINT_COUNT]
    __attribute__((at(0x10008000)));
#else
/* PC端语法检查/仿真时使用普通静态数组。 */
static float g_fft_real[DIF_POINT_COUNT];
static float g_fft_imag[DIF_POINT_COUNT];
static uint16_t g_primary_frame[DIF_POINT_COUNT];
#endif

static DIF_Peak g_primary_peaks[DIF_MAX_PEAKS];
static DIF_Peak g_secondary_peaks[DIF_MAX_PEAKS];
static uint8_t g_primary_peak_count = 0U;
static uint8_t g_secondary_peak_count = 0U;

static uint8_t g_primary_ready = 0U;
static DIF_Result g_last_result;

/* ==================== 内部函数声明 ==================== */
static void DIF_ClearResult(DIF_Result *result);
static float DIF_GetMeanCode(const uint16_t *data);
static void DIF_PrepareWindowedInput(const uint16_t *data, float mean_code);
static void DIF_BitReverse(float *real, float *imag);
static void DIF_ExecuteFFT(float *real, float *imag);
static float DIF_GetBinMagnitudeCode(uint16_t bin);
static float DIF_InterpolatePeakFrequency(uint16_t bin, float sample_rate_hz);
static uint8_t DIF_CollectPeaks(const uint16_t *data,
                                float sample_rate_hz,
                                DIF_Peak *peaks);
static float DIF_GetMatchToleranceHz(float fs1, float fs2);
static uint8_t DIF_FindStablePeaks(const DIF_Peak *primary,
                                   uint8_t primary_count,
                                   const DIF_Peak *secondary,
                                   uint8_t secondary_count,
                                   DIF_StablePeak *stable);
static uint8_t DIF_GetHarmonicOrder(float frequency_hz, float fundamental_hz);
static uint8_t DIF_SelectDesiredHarmonicFamily(const DIF_StablePeak *stable,
                                               uint8_t stable_count,
                                               uint8_t selected_slots[DIF_MAX_DESIRED_COMPONENTS],
                                               uint8_t selected_orders[DIF_MAX_DESIRED_COMPONENTS]);
static uint8_t DIF_IsNearDesired(float frequency_hz,
                                 const DIF_StablePeak *stable,
                                 const uint8_t selected_slots[DIF_MAX_DESIRED_COMPONENTS],
                                 uint8_t selected_count,
                                 float tolerance_hz);
static uint8_t DIF_IsNearAnyStable(float frequency_hz,
                                   const DIF_StablePeak *stable,
                                   uint8_t stable_count,
                                   float tolerance_hz);
static float DIF_FoldAliasFrequency(float analog_frequency_hz,
                                    float sample_rate_hz);
static uint8_t DIF_AliasPairIsConsistent(float primary_alias_hz,
                                         float secondary_alias_hz,
                                         float *refined_primary_alias_hz);
static uint8_t DIF_FindInterferencePair(
    const DIF_Peak *primary,
    uint8_t primary_count,
    const DIF_Peak *secondary,
    uint8_t secondary_count,
    const DIF_StablePeak *stable,
    uint8_t stable_count,
    float tolerance_hz,
    int *primary_index,
    int *secondary_index,
    float *refined_primary_alias_hz);
static uint8_t DIF_SolveLinearSystem(float matrix[DIF_MAX_FIT_DIMENSION][DIF_MAX_FIT_DIMENSION],
                                     float vector[DIF_MAX_FIT_DIMENSION],
                                     float solution[DIF_MAX_FIT_DIMENSION],
                                     uint8_t dimension);
static uint8_t DIF_FitAndSubtractInterference(
    float interference_hz,
    const float desired_hz[DIF_MAX_DESIRED_COMPONENTS],
    uint8_t desired_count,
    float *interference_amplitude_code);

/* ==================== 公共接口 ==================== */
void DIF_Init(void)
{
    memset(g_fft_real, 0, sizeof(g_fft_real));
    memset(g_fft_imag, 0, sizeof(g_fft_imag));
    memset(g_primary_frame, 0, sizeof(g_primary_frame));
    memset(g_primary_peaks, 0, sizeof(g_primary_peaks));
    memset(g_secondary_peaks, 0, sizeof(g_secondary_peaks));

    g_primary_peak_count = 0U;
    g_secondary_peak_count = 0U;
    g_primary_ready = 0U;

    DIF_ClearResult(&g_last_result);
}

uint8_t DIF_StorePrimaryFrame(const uint16_t *adc_data, uint16_t length)
{
    if ((adc_data == 0) || (length != DIF_POINT_COUNT))
    {
        g_primary_ready = 0U;
        return 0U;
    }

    memcpy(g_primary_frame,
           adc_data,
           sizeof(uint16_t) * DIF_POINT_COUNT);

    g_primary_peak_count =
        DIF_CollectPeaks(g_primary_frame,
                         DIF_PRIMARY_SAMPLE_RATE_HZ,
                         g_primary_peaks);

    g_primary_ready = 1U;
    return 1U;
}

DIF_Status DIF_ProcessSecondaryFrame(const uint16_t *adc_data,
                                     uint16_t length,
                                     DIF_Result *result)
{
    DIF_StablePeak stable[DIF_MAX_PEAKS];
    uint8_t selected_slots[DIF_MAX_DESIRED_COMPONENTS] = {0U, 0U, 0U};
    uint8_t selected_orders[DIF_MAX_DESIRED_COMPONENTS] = {0U, 0U, 0U};
    float desired_hz[DIF_MAX_DESIRED_COMPONENTS] = {0.0f, 0.0f, 0.0f};
    float tolerance_hz;
    uint8_t stable_count;
    uint8_t selected_count;
    int primary_interference_index;
    int secondary_interference_index;
    uint8_t i;

    DIF_ClearResult(&g_last_result);

    if (g_primary_ready == 0U)
    {
        g_last_result.status = DIF_STATUS_NO_PRIMARY_FRAME;
        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    if ((adc_data == 0) || (length != DIF_POINT_COUNT))
    {
        g_last_result.status = DIF_STATUS_NUMERIC_ERROR;
        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    g_secondary_peak_count =
        DIF_CollectPeaks(adc_data,
                         DIF_SECONDARY_SAMPLE_RATE_HZ,
                         g_secondary_peaks);

    tolerance_hz =
        DIF_GetMatchToleranceHz(DIF_PRIMARY_SAMPLE_RATE_HZ,
                                DIF_SECONDARY_SAMPLE_RATE_HZ);

    stable_count =
        DIF_FindStablePeaks(g_primary_peaks,
                            g_primary_peak_count,
                            g_secondary_peaks,
                            g_secondary_peak_count,
                            stable);

    if (stable_count == 0U)
    {
        g_last_result.status = DIF_STATUS_NO_STABLE_SIGNAL;
        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    selected_count =
        DIF_SelectDesiredHarmonicFamily(stable,
                                        stable_count,
                                        selected_slots,
                                        selected_orders);

    if (selected_count == 0U)
    {
        g_last_result.status = DIF_STATUS_NO_STABLE_SIGNAL;
        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    g_last_result.desired_count = selected_count;

    for (i = 0U; i < selected_count; i++)
    {
        desired_hz[i] = stable[selected_slots[i]].frequency_hz;
        g_last_result.desired_frequency_hz[i] = desired_hz[i];
    }

    {
        float refined_primary_alias_hz = 0.0f;

        /*
         * 只把“两个采样率下都不稳定、并且能由同一个 >=1MHz 模拟频率
         * 折叠得到”的峰对认作干扰。
         *
         * 这一步能避免：
         * 1. 把真实单频的稳定谐波/前端失真误删；
         * 2. 把随机噪声峰误认成干扰；
         * 3. 当前只有一个真实波形时，因为没有谐波族而直接退出。
         */
        if (DIF_FindInterferencePair(
                g_primary_peaks,
                g_primary_peak_count,
                g_secondary_peaks,
                g_secondary_peak_count,
                stable,
                stable_count,
                tolerance_hz,
                &primary_interference_index,
                &secondary_interference_index,
                &refined_primary_alias_hz) != 0U)
        {
            /*
             * 用两个采样率共同约束得到的 Fs1 混叠频率替代单帧值，
             * 后面联合最小二乘的残余会更小。
             */
            if (refined_primary_alias_hz > 0.0f)
            {
                g_last_result.interference_alias_primary_hz =
                    refined_primary_alias_hz;
            }
        }
        else
        {
            primary_interference_index = -1;
            secondary_interference_index = -1;
        }
    }

    /*
     * 两边都没有通过“双采样率一致性验证”的移动峰：
     * 视为没有可确认的高频单频干扰，保持主帧原样。
     */
    if ((primary_interference_index < 0) &&
        (secondary_interference_index < 0))
    {
        g_last_result.valid = 1U;
        g_last_result.status = DIF_STATUS_NO_INTERFERENCE;
        g_last_result.confidence = 1.0f;

        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    /*
     * Fs2出现明显移动峰，但Fs1没有独立峰：
     * 一个常见原因是 Fs1 下干扰混叠恰好与真实分量重合。
     * 同一采样帧里两个同频正弦无法唯一拆分，纯数字算法不应该“假装成功”。
     */
    if ((primary_interference_index < 0) &&
        (secondary_interference_index >= 0))
    {
        g_last_result.valid = 0U;
        g_last_result.alias_collision = 1U;
        g_last_result.status = DIF_STATUS_ALIAS_COLLISION;
        g_last_result.interference_alias_secondary_hz =
            g_secondary_peaks[secondary_interference_index].frequency_hz;

        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    /*
     * Fs1存在独立移动峰时，可以在主帧中直接做单频抵消。
     * 即使Fs2的干扰恰好撞到某个真实分量，只要Fs1可分离，仍然可以处理。
     */
    g_last_result.interference_detected = 1U;

    if (g_last_result.interference_alias_primary_hz <= 0.0f)
    {
        g_last_result.interference_alias_primary_hz =
            g_primary_peaks[primary_interference_index].frequency_hz;
    }

    if (secondary_interference_index >= 0)
    {
        float move_hz;

        g_last_result.interference_alias_secondary_hz =
            g_secondary_peaks[secondary_interference_index].frequency_hz;

        move_hz =
            fabsf(g_last_result.interference_alias_primary_hz -
                  g_last_result.interference_alias_secondary_hz);

        /*
         * 移动越明显，可信度越高。
         * 这里 20kHz 以上视作非常明显。
         */
        g_last_result.confidence = move_hz / 20000.0f;
        if (g_last_result.confidence > 1.0f)
        {
            g_last_result.confidence = 1.0f;
        }
    }
    else
    {
        /*
         * 新版正常只有在双采样率峰对验证通过时才会进入滤波。
         * 这里保留兼容分支，防止后续扩展时出现未定义置信度。
         */
        g_last_result.confidence = 0.50f;
    }

    if (DIF_FitAndSubtractInterference(
            g_last_result.interference_alias_primary_hz,
            desired_hz,
            selected_count,
            &g_last_result.interference_amplitude_code) == 0U)
    {
        g_last_result.status = DIF_STATUS_NUMERIC_ERROR;

        if (result != 0)
        {
            *result = g_last_result;
        }
        return g_last_result.status;
    }

    g_last_result.valid = 1U;
    g_last_result.status = DIF_STATUS_OK;

    if (result != 0)
    {
        *result = g_last_result;
    }

    return g_last_result.status;
}

const uint16_t *DIF_GetFilteredPrimaryFrame(void)
{
    if (g_primary_ready == 0U)
    {
        return 0;
    }

    return g_primary_frame;
}

const DIF_Result *DIF_GetLastResult(void)
{
    return &g_last_result;
}

/* ==================== 结果与均值 ==================== */
static void DIF_ClearResult(DIF_Result *result)
{
    uint8_t i;

    if (result == 0)
    {
        return;
    }

    result->status = DIF_STATUS_NO_PRIMARY_FRAME;
    result->valid = 0U;
    result->interference_detected = 0U;
    result->alias_collision = 0U;
    result->desired_count = 0U;

    for (i = 0U; i < DIF_MAX_DESIRED_COMPONENTS; i++)
    {
        result->desired_frequency_hz[i] = 0.0f;
    }

    result->interference_alias_primary_hz = 0.0f;
    result->interference_alias_secondary_hz = 0.0f;
    result->interference_amplitude_code = 0.0f;
    result->confidence = 0.0f;
}

static float DIF_GetMeanCode(const uint16_t *data)
{
    uint32_t sum = 0U;
    uint16_t i;

    for (i = 0U; i < DIF_POINT_COUNT; i++)
    {
        sum += data[i];
    }

    return (float)sum / (float)DIF_POINT_COUNT;
}

/* ==================== FFT预处理 ==================== */
static void DIF_PrepareWindowedInput(const uint16_t *data, float mean_code)
{
    uint16_t i;

    /*
     * Hann窗：
     * w[n] = 0.5 - 0.5*cos(2*pi*n/(N-1))
     *
     * 不保存4096点窗表，使用递推生成，节省16KB SRAM。
     */
    const float step =
        2.0f * DIF_PI / (float)(DIF_POINT_COUNT - 1U);

    const float step_cos = cosf(step);
    const float step_sin = sinf(step);

    float osc_cos = 1.0f;
    float osc_sin = 0.0f;

    for (i = 0U; i < DIF_POINT_COUNT; i++)
    {
        float window = 0.5f - 0.5f * osc_cos;
        float next_cos;
        float next_sin;

        g_fft_real[i] =
            ((float)data[i] - mean_code) * window;
        g_fft_imag[i] = 0.0f;

        next_cos = osc_cos * step_cos - osc_sin * step_sin;
        next_sin = osc_cos * step_sin + osc_sin * step_cos;
        osc_cos = next_cos;
        osc_sin = next_sin;

        if (((i + 1U) % DIF_OSC_RENORMALIZE_STEP) == 0U)
        {
            float norm = sqrtf(osc_cos * osc_cos + osc_sin * osc_sin);
            if (norm > 0.000001f)
            {
                osc_cos /= norm;
                osc_sin /= norm;
            }
        }
    }
}

/* ==================== 基2 FFT ==================== */
static void DIF_BitReverse(float *real, float *imag)
{
    uint16_t i;
    uint16_t j = 0U;

    for (i = 1U; i < DIF_POINT_COUNT; i++)
    {
        uint16_t bit = DIF_POINT_COUNT >> 1U;

        while ((j & bit) != 0U)
        {
            j ^= bit;
            bit >>= 1U;
        }

        j ^= bit;

        if (i < j)
        {
            float temp;

            temp = real[i];
            real[i] = real[j];
            real[j] = temp;

            temp = imag[i];
            imag[i] = imag[j];
            imag[j] = temp;
        }
    }
}

static void DIF_ExecuteFFT(float *real, float *imag)
{
    uint16_t length;

    DIF_BitReverse(real, imag);

    for (length = 2U; length <= DIF_POINT_COUNT; length <<= 1U)
    {
        uint16_t half_length = length >> 1U;
        float angle = -2.0f * DIF_PI / (float)length;
        float step_cos = cosf(angle);
        float step_sin = sinf(angle);
        uint16_t block_start;

        for (block_start = 0U;
             block_start < DIF_POINT_COUNT;
             block_start = (uint16_t)(block_start + length))
        {
            float w_cos = 1.0f;
            float w_sin = 0.0f;
            uint16_t j;

            for (j = 0U; j < half_length; j++)
            {
                uint16_t even_index = (uint16_t)(block_start + j);
                uint16_t odd_index = (uint16_t)(even_index + half_length);

                float odd_real =
                    real[odd_index] * w_cos -
                    imag[odd_index] * w_sin;

                float odd_imag =
                    real[odd_index] * w_sin +
                    imag[odd_index] * w_cos;

                float even_real = real[even_index];
                float even_imag = imag[even_index];

                float next_w_cos;
                float next_w_sin;

                real[even_index] = even_real + odd_real;
                imag[even_index] = even_imag + odd_imag;
                real[odd_index] = even_real - odd_real;
                imag[odd_index] = even_imag - odd_imag;

                next_w_cos =
                    w_cos * step_cos - w_sin * step_sin;
                next_w_sin =
                    w_cos * step_sin + w_sin * step_cos;

                w_cos = next_w_cos;
                w_sin = next_w_sin;

                if (((j + 1U) % DIF_TWIDDLE_RENORMALIZE_STEP) == 0U)
                {
                    float norm =
                        sqrtf(w_cos * w_cos + w_sin * w_sin);

                    if (norm > 0.000001f)
                    {
                        w_cos /= norm;
                        w_sin /= norm;
                    }
                }
            }
        }
    }
}

/* ==================== 幅度谱/峰值 ==================== */
static float DIF_GetBinMagnitudeCode(uint16_t bin)
{
    float re;
    float im;

    if (bin > DIF_HALF_COUNT)
    {
        return 0.0f;
    }

    re = g_fft_real[bin];
    im = g_fft_imag[bin];

    /*
     * Hann窗 coherent gain ≈ 0.5。
     * 对峰值排序来说统一比例不影响；
     * 这里直接用 4/N 折算到近似 ADC 峰值码值，便于门限直观。
     */
    return sqrtf(re * re + im * im) *
           (4.0f / (float)DIF_POINT_COUNT);
}

static float DIF_InterpolatePeakFrequency(uint16_t bin, float sample_rate_hz)
{
    float bin_hz = sample_rate_hz / (float)DIF_POINT_COUNT;
    float delta = 0.0f;

    if ((bin > 0U) && (bin < DIF_HALF_COUNT))
    {
        float left = DIF_GetBinMagnitudeCode((uint16_t)(bin - 1U));
        float center = DIF_GetBinMagnitudeCode(bin);
        float right = DIF_GetBinMagnitudeCode((uint16_t)(bin + 1U));

        if ((left > 0.000001f) &&
            (center > 0.000001f) &&
            (right > 0.000001f))
        {
            float y1 = logf(left);
            float y2 = logf(center);
            float y3 = logf(right);
            float denominator = y1 - 2.0f * y2 + y3;

            if (fabsf(denominator) > 0.000001f)
            {
                delta = 0.5f * (y1 - y3) / denominator;

                if (delta > 0.5f)
                {
                    delta = 0.5f;
                }
                else if (delta < -0.5f)
                {
                    delta = -0.5f;
                }
            }
        }
    }

    return ((float)bin + delta) * bin_hz;
}

static uint8_t DIF_CollectPeaks(const uint16_t *data,
                                float sample_rate_hz,
                                DIF_Peak *peaks)
{
    float mean_code;
    float bin_hz;
    uint16_t first_bin;
    uint16_t last_bin;
    uint16_t bin;
    float strongest = 0.0f;
    float threshold;
    uint8_t count = 0U;

    if ((data == 0) || (peaks == 0))
    {
        return 0U;
    }

    memset(peaks, 0, sizeof(DIF_Peak) * DIF_MAX_PEAKS);

    mean_code = DIF_GetMeanCode(data);
    DIF_PrepareWindowedInput(data, mean_code);
    DIF_ExecuteFFT(g_fft_real, g_fft_imag);

    bin_hz = sample_rate_hz / (float)DIF_POINT_COUNT;

    first_bin = (uint16_t)(DIF_ALIAS_SEARCH_MIN_HZ / bin_hz);
    if (first_bin < 1U)
    {
        first_bin = 1U;
    }

    /*
     * 留一个bin给右邻点，避免越界。
     */
    last_bin = DIF_HALF_COUNT - 1U;

    /* 第一遍只找全带最强峰，用来生成相对门限。 */
    for (bin = first_bin; bin <= last_bin; bin++)
    {
        float current = DIF_GetBinMagnitudeCode(bin);

        if (current > strongest)
        {
            strongest = current;
        }
    }

    threshold = strongest * DIF_MIN_RELATIVE_PEAK_RATIO;
    if (threshold < DIF_MIN_ABSOLUTE_PEAK_CODE)
    {
        threshold = DIF_MIN_ABSOLUTE_PEAK_CODE;
    }

    /*
     * 第二遍找局部峰，并维持“幅值从大到小”的前12个峰。
     * 不保存完整2049点幅度谱，节省约8KB SRAM。
     */
    for (bin = first_bin; bin <= last_bin; bin++)
    {
        float left = DIF_GetBinMagnitudeCode((uint16_t)(bin - 1U));
        float center = DIF_GetBinMagnitudeCode(bin);
        float right = DIF_GetBinMagnitudeCode((uint16_t)(bin + 1U));

        uint8_t insert_pos;
        uint8_t near_existing = 0U;
        uint8_t p;

        if ((center < threshold) ||
            (center < left) ||
            (center < right))
        {
            continue;
        }

        for (p = 0U; p < count; p++)
        {
            uint16_t selected_bin = peaks[p].bin;
            uint16_t difference =
                (bin >= selected_bin) ?
                (uint16_t)(bin - selected_bin) :
                (uint16_t)(selected_bin - bin);

            if (difference <= DIF_PEAK_GUARD_BINS)
            {
                near_existing = 1U;

                /*
                 * 同一主瓣附近只保留更强者。
                 */
                if (center > peaks[p].amplitude_code)
                {
                    peaks[p].bin = bin;
                    peaks[p].frequency_hz =
                        DIF_InterpolatePeakFrequency(bin, sample_rate_hz);
                    peaks[p].amplitude_code = center;
                }

                break;
            }
        }

        if (near_existing != 0U)
        {
            continue;
        }

        insert_pos = count;

        if (insert_pos > DIF_MAX_PEAKS)
        {
            insert_pos = DIF_MAX_PEAKS;
        }

        while ((insert_pos > 0U) &&
               (center > peaks[insert_pos - 1U].amplitude_code))
        {
            if (insert_pos < DIF_MAX_PEAKS)
            {
                peaks[insert_pos] = peaks[insert_pos - 1U];
            }
            insert_pos--;
        }

        if (insert_pos < DIF_MAX_PEAKS)
        {
            peaks[insert_pos].bin = bin;
            peaks[insert_pos].frequency_hz =
                DIF_InterpolatePeakFrequency(bin, sample_rate_hz);
            peaks[insert_pos].amplitude_code = center;

            if (count < DIF_MAX_PEAKS)
            {
                count++;
            }
        }
    }

    return count;
}

/* ==================== 双采样率稳定峰 ==================== */
static float DIF_GetMatchToleranceHz(float fs1, float fs2)
{
    float bin1 = fs1 / (float)DIF_POINT_COUNT;
    float bin2 = fs2 / (float)DIF_POINT_COUNT;
    float tolerance = 4.0f * ((bin1 > bin2) ? bin1 : bin2);

    if (tolerance < DIF_STABLE_MATCH_MIN_HZ)
    {
        tolerance = DIF_STABLE_MATCH_MIN_HZ;
    }

    return tolerance;
}

static uint8_t DIF_FindStablePeaks(const DIF_Peak *primary,
                                   uint8_t primary_count,
                                   const DIF_Peak *secondary,
                                   uint8_t secondary_count,
                                   DIF_StablePeak *stable)
{
    uint8_t used_secondary[DIF_MAX_PEAKS] = {0U};
    uint8_t stable_count = 0U;
    float tolerance =
        DIF_GetMatchToleranceHz(DIF_PRIMARY_SAMPLE_RATE_HZ,
                                DIF_SECONDARY_SAMPLE_RATE_HZ);

    uint8_t i;

    for (i = 0U; i < primary_count; i++)
    {
        uint8_t j;
        int best_j = -1;
        float best_difference = 1.0e30f;
        float f1 = primary[i].frequency_hz;

        /*
         * 真正被测分量只在 10~500kHz；
         * 这里给500k边界留到550kHz的搜索余量。
         */
        if ((f1 < DIF_SIGNAL_MIN_HZ) ||
            (f1 > DIF_SIGNAL_MATCH_MAX_HZ))
        {
            continue;
        }

        for (j = 0U; j < secondary_count; j++)
        {
            float f2;
            float difference;

            if (used_secondary[j] != 0U)
            {
                continue;
            }

            f2 = secondary[j].frequency_hz;

            if ((f2 < DIF_SIGNAL_MIN_HZ) ||
                (f2 > DIF_SIGNAL_MATCH_MAX_HZ))
            {
                continue;
            }

            difference = fabsf(f1 - f2);

            if ((difference <= tolerance) &&
                (difference < best_difference))
            {
                best_difference = difference;
                best_j = (int)j;
            }
        }

        if ((best_j >= 0) &&
            (stable_count < DIF_MAX_PEAKS))
        {
            float a1 = primary[i].amplitude_code;
            float a2 = secondary[best_j].amplitude_code;
            float weight1 = a1 * a1 + 0.01f;
            float weight2 = a2 * a2 + 0.01f;

            used_secondary[best_j] = 1U;

            stable[stable_count].primary_index = i;
            stable[stable_count].secondary_index = (uint8_t)best_j;

            /*
             * 两帧频率做幅值平方加权平均，提高频率稳定性。
             */
            stable[stable_count].frequency_hz =
                (f1 * weight1 + secondary[best_j].frequency_hz * weight2) /
                (weight1 + weight2);

            stable[stable_count].amplitude_code =
                0.5f * (a1 + a2);

            stable_count++;
        }
    }

    return stable_count;
}

/* ==================== 选择真实谐波族 ==================== */
static uint8_t DIF_GetHarmonicOrder(float frequency_hz, float fundamental_hz)
{
    float ratio;
    int order;

    if ((frequency_hz <= 0.0f) || (fundamental_hz <= 0.0f))
    {
        return 0U;
    }

    ratio = frequency_hz / fundamental_hz;
    order = (int)(ratio + 0.5f);

    if ((order < 1) || (order > (int)DIF_MAX_HARMONIC_ORDER))
    {
        return 0U;
    }

    if (fabsf(ratio - (float)order) >
        DIF_HARMONIC_RATIO_TOLERANCE)
    {
        return 0U;
    }

    return (uint8_t)order;
}

static uint8_t DIF_SelectDesiredHarmonicFamily(
    const DIF_StablePeak *stable,
    uint8_t stable_count,
    uint8_t selected_slots[DIF_MAX_DESIRED_COMPONENTS],
    uint8_t selected_orders[DIF_MAX_DESIRED_COMPONENTS])
{
    uint8_t i;
    int best_fundamental_slot = -1;
    uint8_t best_match_count = 0U;
    float best_score = 0.0f;

    if ((stable == 0) || (stable_count == 0U))
    {
        return 0U;
    }

    /*
     * 题目明确 ub = 基波 + 1或2个谐波。
     * 因此真正的一组分量应能互相解释为整数倍。
     */
    for (i = 0U; i < stable_count; i++)
    {
        uint8_t j;
        uint8_t match_count = 1U;
        float score = stable[i].amplitude_code;
        float f0 = stable[i].frequency_hz;

        for (j = 0U; j < stable_count; j++)
        {
            uint8_t order;

            if (j == i)
            {
                continue;
            }

            order = DIF_GetHarmonicOrder(stable[j].frequency_hz, f0);

            if (order >= 2U)
            {
                match_count++;
                score += stable[j].amplitude_code;
            }
        }

        if ((match_count > best_match_count) ||
            ((match_count == best_match_count) &&
             (score > best_score)))
        {
            best_match_count = match_count;
            best_score = score;
            best_fundamental_slot = (int)i;
        }
    }

    /*
     * 重要修正：
     *
     * 正式题目通常是“基波+1/2个谐波”，但现场调试经常只输入一个正弦
     * 再叠加 1MHz 干扰。
     *
     * 旧版本强制要求至少两个稳定谐波关系，因此：
     *   单个真实正弦 -> best_match_count=1 -> 直接返回失败
     *   -> 主流程拿回未滤波 Fs1 数据
     *   -> 1MHz 在 1.4MSPS 下混叠成约400kHz
     *   -> 旧 FFT 又可能把400kHz误判成“谐波1”。
     *
     * 现在：
     * - 有可靠谐波族：仍按原来的谐波族选择；
     * - 没有谐波族但存在稳定峰：选“最强稳定峰”作为单个真实信号。
     */
    if ((best_fundamental_slot < 0) ||
        (best_match_count < 2U))
    {
        uint8_t strongest_slot = 0U;

        for (i = 1U; i < stable_count; i++)
        {
            if (stable[i].amplitude_code >
                stable[strongest_slot].amplitude_code)
            {
                strongest_slot = i;
            }
        }

        selected_slots[0] = strongest_slot;
        selected_orders[0] = 1U;
        return 1U;
    }

    selected_slots[0] = (uint8_t)best_fundamental_slot;
    selected_orders[0] = 1U;

    {
        uint8_t selected_count = 1U;

        for (i = 0U; i < stable_count; i++)
        {
            uint8_t order;

            if (i == (uint8_t)best_fundamental_slot)
            {
                continue;
            }

            order = DIF_GetHarmonicOrder(
                stable[i].frequency_hz,
                stable[best_fundamental_slot].frequency_hz);

            if (order < 2U)
            {
                continue;
            }

            if (selected_count < DIF_MAX_DESIRED_COMPONENTS)
            {
                selected_slots[selected_count] = i;
                selected_orders[selected_count] = order;
                selected_count++;
            }
            else
            {
                /*
                 * 超过3个稳定谐波时，只保留幅值更大的两个谐波。
                 * 正常题目最多只会有两个谐波。
                 */
                uint8_t weakest = 1U;
                uint8_t s;

                for (s = 2U; s < DIF_MAX_DESIRED_COMPONENTS; s++)
                {
                    if (stable[selected_slots[s]].amplitude_code <
                        stable[selected_slots[weakest]].amplitude_code)
                    {
                        weakest = s;
                    }
                }

                if (stable[i].amplitude_code >
                    stable[selected_slots[weakest]].amplitude_code)
                {
                    selected_slots[weakest] = i;
                    selected_orders[weakest] = order;
                }
            }
        }

        return selected_count;
    }
}

/* ==================== 找移动的干扰峰 ==================== */
static uint8_t DIF_IsNearDesired(
    float frequency_hz,
    const DIF_StablePeak *stable,
    const uint8_t selected_slots[DIF_MAX_DESIRED_COMPONENTS],
    uint8_t selected_count,
    float tolerance_hz)
{
    uint8_t i;

    for (i = 0U; i < selected_count; i++)
    {
        float desired_hz =
            stable[selected_slots[i]].frequency_hz;

        if (fabsf(frequency_hz - desired_hz) <= tolerance_hz)
        {
            return 1U;
        }
    }

    return 0U;
}

static uint8_t DIF_IsNearAnyStable(
    float frequency_hz,
    const DIF_StablePeak *stable,
    uint8_t stable_count,
    float tolerance_hz)
{
    uint8_t i;

    for (i = 0U; i < stable_count; i++)
    {
        if (fabsf(frequency_hz - stable[i].frequency_hz) <= tolerance_hz)
        {
            return 1U;
        }
    }

    return 0U;
}

/*
 * 把任意模拟频率折叠到 [0, Fs/2] 的 ADC 可见混叠频率。
 */
static float DIF_FoldAliasFrequency(float analog_frequency_hz,
                                    float sample_rate_hz)
{
    float wrapped;

    if ((analog_frequency_hz < 0.0f) ||
        (sample_rate_hz <= 0.0f))
    {
        return 0.0f;
    }

    wrapped = fmodf(analog_frequency_hz, sample_rate_hz);

    if (wrapped < 0.0f)
    {
        wrapped += sample_rate_hz;
    }

    if (wrapped > 0.5f * sample_rate_hz)
    {
        wrapped = sample_rate_hz - wrapped;
    }

    return fabsf(wrapped);
}

/*
 * 判断两个采样率下的移动峰能否由同一个 >=1MHz 模拟单频干扰产生。
 *
 * 对 Fs1 可见混叠 a1，原模拟频率候选满足：
 *   fJ = k*Fs1 + a1
 * 或
 *   fJ = k*Fs1 - a1
 *
 * 枚举有限个 k，再看该 fJ 在 Fs2 下折叠后是否接近 a2。
 *
 * 如果匹配，同时用 Fs1/Fs2 两边反推出的原频率做平均，
 * 再折回 Fs1，得到一个更稳的干扰混叠频率给最小二乘使用。
 */
static uint8_t DIF_AliasPairIsConsistent(
    float primary_alias_hz,
    float secondary_alias_hz,
    float *refined_primary_alias_hz)
{
    uint16_t k1;
    uint16_t k2;
    float best_difference = 1.0e30f;
    float best_original_hz = 0.0f;
    float tolerance =
        DIF_GetMatchToleranceHz(DIF_PRIMARY_SAMPLE_RATE_HZ,
                                DIF_SECONDARY_SAMPLE_RATE_HZ);

    if (tolerance < DIF_ALIAS_PAIR_TOLERANCE_MIN_HZ)
    {
        tolerance = DIF_ALIAS_PAIR_TOLERANCE_MIN_HZ;
    }

    /*
     * 分别枚举：
     * f1 = k1*Fs1 +/- alias1
     * f2 = k2*Fs2 +/- alias2
     *
     * 选两边原频率最接近的一对。
     */
    for (k1 = 0U; k1 <= DIF_ALIAS_HYPOTHESIS_MAX_ORDER; k1++)
    {
        uint8_t sign1;

        for (sign1 = 0U; sign1 < 2U; sign1++)
        {
            float original1 =
                (float)k1 * DIF_PRIMARY_SAMPLE_RATE_HZ +
                ((sign1 == 0U) ? primary_alias_hz : -primary_alias_hz);

            if (original1 < DIF_INTERFERENCE_MIN_ORIGINAL_HZ)
            {
                continue;
            }

            for (k2 = 0U; k2 <= DIF_ALIAS_HYPOTHESIS_MAX_ORDER; k2++)
            {
                uint8_t sign2;

                for (sign2 = 0U; sign2 < 2U; sign2++)
                {
                    float original2 =
                        (float)k2 * DIF_SECONDARY_SAMPLE_RATE_HZ +
                        ((sign2 == 0U) ? secondary_alias_hz : -secondary_alias_hz);

                    float difference;

                    if (original2 < DIF_INTERFERENCE_MIN_ORIGINAL_HZ)
                    {
                        continue;
                    }

                    difference = fabsf(original1 - original2);

                    if (difference < best_difference)
                    {
                        best_difference = difference;
                        best_original_hz = 0.5f * (original1 + original2);
                    }
                }
            }
        }
    }

    if ((best_original_hz <= 0.0f) ||
        (best_difference > tolerance))
    {
        return 0U;
    }

    if (refined_primary_alias_hz != 0)
    {
        *refined_primary_alias_hz =
            DIF_FoldAliasFrequency(best_original_hz,
                                   DIF_PRIMARY_SAMPLE_RATE_HZ);
    }

    return 1U;
}

/*
 * 找真正的“移动干扰峰对”。
 *
 * 与旧版最大的区别：
 * 旧版只排除“被选中的 desired”，其它稳定峰可能被误删；
 * 新版排除“所有稳定峰”，然后要求 Fs1/Fs2 的两个移动峰满足
 * 同一个 >=1MHz 模拟频率的混叠关系。
 */
static uint8_t DIF_FindInterferencePair(
    const DIF_Peak *primary,
    uint8_t primary_count,
    const DIF_Peak *secondary,
    uint8_t secondary_count,
    const DIF_StablePeak *stable,
    uint8_t stable_count,
    float tolerance_hz,
    int *primary_index,
    int *secondary_index,
    float *refined_primary_alias_hz)
{
    uint8_t i;
    float best_score = -1.0f;
    int best_primary = -1;
    int best_secondary = -1;
    float best_refined_alias = 0.0f;

    if ((primary_index == 0) ||
        (secondary_index == 0))
    {
        return 0U;
    }

    *primary_index = -1;
    *secondary_index = -1;

    if (refined_primary_alias_hz != 0)
    {
        *refined_primary_alias_hz = 0.0f;
    }

    for (i = 0U; i < primary_count; i++)
    {
        uint8_t j;

        /*
         * 真实低频信号在两个采样率下应稳定存在。
         * 任何靠近 stable 的峰都不允许当成干扰。
         */
        if (DIF_IsNearAnyStable(primary[i].frequency_hz,
                                stable,
                                stable_count,
                                tolerance_hz) != 0U)
        {
            continue;
        }

        for (j = 0U; j < secondary_count; j++)
        {
            float refined_alias = 0.0f;
            float score;

            if (DIF_IsNearAnyStable(secondary[j].frequency_hz,
                                    stable,
                                    stable_count,
                                    tolerance_hz) != 0U)
            {
                continue;
            }

            if (DIF_AliasPairIsConsistent(
                    primary[i].frequency_hz,
                    secondary[j].frequency_hz,
                    &refined_alias) == 0U)
            {
                continue;
            }

            /*
             * 优先选择两帧都明显的强峰。
             * 用几何平均的等价形式，避免其中一帧特别大就完全支配结果。
             */
            score =
                primary[i].amplitude_code *
                secondary[j].amplitude_code;

            if (score > best_score)
            {
                best_score = score;
                best_primary = (int)i;
                best_secondary = (int)j;
                best_refined_alias = refined_alias;
            }
        }
    }

    if ((best_primary < 0) ||
        (best_secondary < 0))
    {
        return 0U;
    }

    *primary_index = best_primary;
    *secondary_index = best_secondary;

    if (refined_primary_alias_hz != 0)
    {
        *refined_primary_alias_hz = best_refined_alias;
    }

    return 1U;
}

/* ==================== 联合最小二乘并只减干扰 ==================== */
static uint8_t DIF_SolveLinearSystem(
    float matrix[DIF_MAX_FIT_DIMENSION][DIF_MAX_FIT_DIMENSION],
    float vector[DIF_MAX_FIT_DIMENSION],
    float solution[DIF_MAX_FIT_DIMENSION],
    uint8_t dimension)
{
    uint8_t col;

    for (col = 0U; col < dimension; col++)
    {
        uint8_t row;
        uint8_t pivot = col;
        float max_abs = fabsf(matrix[col][col]);

        for (row = (uint8_t)(col + 1U); row < dimension; row++)
        {
            float value = fabsf(matrix[row][col]);

            if (value > max_abs)
            {
                max_abs = value;
                pivot = row;
            }
        }

        if (max_abs < 1.0e-6f)
        {
            return 0U;
        }

        if (pivot != col)
        {
            uint8_t k;
            float temp;

            for (k = col; k < dimension; k++)
            {
                temp = matrix[col][k];
                matrix[col][k] = matrix[pivot][k];
                matrix[pivot][k] = temp;
            }

            temp = vector[col];
            vector[col] = vector[pivot];
            vector[pivot] = temp;
        }

        {
            float pivot_value = matrix[col][col];
            uint8_t k;

            for (k = col; k < dimension; k++)
            {
                matrix[col][k] /= pivot_value;
            }

            vector[col] /= pivot_value;
        }

        for (row = 0U; row < dimension; row++)
        {
            float factor;
            uint8_t k;

            if (row == col)
            {
                continue;
            }

            factor = matrix[row][col];

            if (fabsf(factor) < 1.0e-12f)
            {
                continue;
            }

            for (k = col; k < dimension; k++)
            {
                matrix[row][k] -=
                    factor * matrix[col][k];
            }

            vector[row] -= factor * vector[col];
        }
    }

    for (col = 0U; col < dimension; col++)
    {
        solution[col] = vector[col];
    }

    return 1U;
}

static uint8_t DIF_FitAndSubtractInterference(
    float interference_hz,
    const float desired_hz[DIF_MAX_DESIRED_COMPONENTS],
    uint8_t desired_count,
    float *interference_amplitude_code)
{
    float matrix[DIF_MAX_FIT_DIMENSION][DIF_MAX_FIT_DIMENSION] = {{0.0f}};
    float vector[DIF_MAX_FIT_DIMENSION] = {0.0f};
    float solution[DIF_MAX_FIT_DIMENSION] = {0.0f};

    float tone_hz[DIF_MAX_FIT_TONES] = {0.0f, 0.0f, 0.0f, 0.0f};
    float osc_cos[DIF_MAX_FIT_TONES] = {1.0f, 1.0f, 1.0f, 1.0f};
    float osc_sin[DIF_MAX_FIT_TONES] = {0.0f, 0.0f, 0.0f, 0.0f};
    float step_cos[DIF_MAX_FIT_TONES] = {0.0f, 0.0f, 0.0f, 0.0f};
    float step_sin[DIF_MAX_FIT_TONES] = {0.0f, 0.0f, 0.0f, 0.0f};

    uint8_t tone_count;
    uint8_t dimension;
    uint8_t interference_tone_index;
    uint16_t n;
    uint8_t i;

    if ((desired_count > DIF_MAX_DESIRED_COMPONENTS) ||
        (interference_hz <= 0.0f))
    {
        return 0U;
    }

    tone_count = (uint8_t)(desired_count + 1U);

    if (tone_count > DIF_MAX_FIT_TONES)
    {
        return 0U;
    }

    for (i = 0U; i < desired_count; i++)
    {
        tone_hz[i] = desired_hz[i];
    }

    interference_tone_index = desired_count;
    tone_hz[interference_tone_index] = interference_hz;

    dimension = (uint8_t)(1U + 2U * tone_count);

    for (i = 0U; i < tone_count; i++)
    {
        float angle =
            2.0f * DIF_PI * tone_hz[i] /
            DIF_PRIMARY_SAMPLE_RATE_HZ;

        step_cos[i] = cosf(angle);
        step_sin[i] = sinf(angle);
    }

    /*
     * 正规方程：
     * y[n] = d
     *      + C1*cos(w1*n) + S1*sin(w1*n)
     *      + ...
     *      + CJ*cos(wJ*n) + SJ*sin(wJ*n)
     *
     * 最多9个未知数，4096个观测，过定约束非常充分。
     */
    for (n = 0U; n < DIF_POINT_COUNT; n++)
    {
        float basis[DIF_MAX_FIT_DIMENSION] = {0.0f};
        float y = (float)g_primary_frame[n];
        uint8_t r;
        uint8_t c;

        basis[0] = 1.0f;

        for (i = 0U; i < tone_count; i++)
        {
            basis[1U + 2U * i] = osc_cos[i];
            basis[2U + 2U * i] = osc_sin[i];
        }

        for (r = 0U; r < dimension; r++)
        {
            vector[r] += basis[r] * y;

            for (c = r; c < dimension; c++)
            {
                matrix[r][c] +=
                    basis[r] * basis[c];
            }
        }

        for (i = 0U; i < tone_count; i++)
        {
            float next_cos =
                osc_cos[i] * step_cos[i] -
                osc_sin[i] * step_sin[i];

            float next_sin =
                osc_cos[i] * step_sin[i] +
                osc_sin[i] * step_cos[i];

            osc_cos[i] = next_cos;
            osc_sin[i] = next_sin;
        }

        if (((n + 1U) % DIF_OSC_RENORMALIZE_STEP) == 0U)
        {
            for (i = 0U; i < tone_count; i++)
            {
                float norm =
                    sqrtf(osc_cos[i] * osc_cos[i] +
                          osc_sin[i] * osc_sin[i]);

                if (norm > 0.000001f)
                {
                    osc_cos[i] /= norm;
                    osc_sin[i] /= norm;
                }
            }
        }
    }

    /* 对称矩阵补下三角。 */
    for (i = 0U; i < dimension; i++)
    {
        uint8_t j;

        for (j = 0U; j < i; j++)
        {
            matrix[i][j] = matrix[j][i];
        }
    }

    if (DIF_SolveLinearSystem(matrix,
                              vector,
                              solution,
                              dimension) == 0U)
    {
        return 0U;
    }

    {
        uint8_t c_index =
            (uint8_t)(1U + 2U * interference_tone_index);

        uint8_t s_index =
            (uint8_t)(2U + 2U * interference_tone_index);

        float c_interference = solution[c_index];
        float s_interference = solution[s_index];

        float j_step_angle =
            2.0f * DIF_PI * interference_hz /
            DIF_PRIMARY_SAMPLE_RATE_HZ;

        float j_step_cos = cosf(j_step_angle);
        float j_step_sin = sinf(j_step_angle);

        float j_cos = 1.0f;
        float j_sin = 0.0f;

        if (interference_amplitude_code != 0)
        {
            *interference_amplitude_code =
                sqrtf(c_interference * c_interference +
                      s_interference * s_interference);
        }

        /*
         * 只减掉干扰项。
         * DC 和全部真实被测分量保持原样。
         */
        for (n = 0U; n < DIF_POINT_COUNT; n++)
        {
            float interference_value =
                c_interference * j_cos +
                s_interference * j_sin;

            float clean =
                (float)g_primary_frame[n] -
                interference_value;

            float next_cos;
            float next_sin;

            if (clean < 0.0f)
            {
                clean = 0.0f;
            }
            else if (clean > 4095.0f)
            {
                clean = 4095.0f;
            }

            g_primary_frame[n] =
                (uint16_t)(clean + 0.5f);

            next_cos =
                j_cos * j_step_cos -
                j_sin * j_step_sin;

            next_sin =
                j_cos * j_step_sin +
                j_sin * j_step_cos;

            j_cos = next_cos;
            j_sin = next_sin;

            if (((n + 1U) % DIF_OSC_RENORMALIZE_STEP) == 0U)
            {
                float norm =
                    sqrtf(j_cos * j_cos + j_sin * j_sin);

                if (norm > 0.000001f)
                {
                    j_cos /= norm;
                    j_sin /= norm;
                }
            }
        }
    }

    return 1U;
}
