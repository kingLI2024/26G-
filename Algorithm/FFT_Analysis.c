#include "FFT_Analysis.h"
#include <math.h>
#include <string.h>

/*
 ******************************************************************************
 * @file    FFT_Analysis.c
 * @brief   4096 点 FFT 基础稳定版
 *
 * 当前思路（对应“采样 -> FFT -> 反算参数”）：
 *
 * ADC 4096 点
 *   -> 求平均值，去掉 1.65V 左右直流偏置
 *   -> Hann 窗
 *   -> 4096 点基 2 FFT
 *   -> 正频率幅度谱
 *   -> 搜索多个候选谱峰
 *   -> 三点对数抛物线插值得到频率
 *   -> 利用“基波 + 整数次谐波”关系筛选真正分量
 *   -> 在最终频率处做一次单频相关，计算幅值和相位
 *
 * 与之前复杂版本相比：
 * 1. 删除多轮、几十次相关搜索频率的做法，先追求稳定和容易排错；
 * 2. 保留 Hann 窗 + 三点插值，这已经足够让频率达到题目所需的量级；
 * 3. 幅值只在最终频率处做一次相关计算，避免 FFT 栅栏效应造成明显幅值偏小；
 * 4. 基频不是简单取“最大峰”，而是利用题目已知的整数谐波关系判断。
 ******************************************************************************
 */

#define FFT_PI                         3.14159265358979323846f
#define FFT_HALF_COUNT                 (FFT_ANALYSIS_POINT_COUNT / 2U)
#define FFT_SPECTRUM_COUNT             (FFT_HALF_COUNT + 1U)

/* 候选峰数量比最终结果多一些，用于排除噪声峰。 */
#define FFT_MAX_CANDIDATES             8U

/* Hann 主瓣附近不重复取峰。 */
#define FFT_PEAK_GUARD_BINS            5U

/* 粗略门限：先保证能稳定找出真正分量。 */
#define FFT_MIN_ABSOLUTE_PEAK_MV       0.8f
#define FFT_MIN_RELATIVE_PEAK_RATIO    0.015f

/* 谐波比例误差容限。题目谐波本身是整数倍，这里只用于排除假峰。 */
#define FFT_HARMONIC_RATIO_TOLERANCE   0.035f
#define FFT_MAX_HARMONIC_ORDER         50U

/* FFT 旋转因子递推一段时间后做一次归一化，减小 float 累计误差。 */
#define FFT_TWIDDLE_RENORMALIZE_STEP   128U

/* 静态数组，避免占用函数栈。 */
static float g_fft_real[FFT_ANALYSIS_POINT_COUNT];
static float g_fft_imag[FFT_ANALYSIS_POINT_COUNT];
static float g_fft_magnitude_mv[FFT_SPECTRUM_COUNT];
static float g_hann_window[FFT_ANALYSIS_POINT_COUNT];
static float g_hann_sum = 0.0f;

FFT_AnalysisResult g_fft_result;
volatile uint16_t g_fft_debug_adc_min = 0U;
volatile uint16_t g_fft_debug_adc_max = 0U;
volatile float g_fft_debug_adc_mean = 0.0f;
volatile float g_fft_debug_adc_component_mvpk[FFT_MAX_COMPONENTS] = {0.0f, 0.0f, 0.0f};
volatile float g_fft_debug_input_component_mvpk[FFT_MAX_COMPONENTS] = {0.0f, 0.0f, 0.0f};

typedef struct
{
    uint16_t bin;
    float frequency_hz;
    float spectrum_amplitude_mv;
} FFT_PeakCandidate;

static FFT_PeakCandidate g_candidates[FFT_MAX_CANDIDATES];

/* ==================== 内部函数声明 ==================== */
static void FFT_ClearResult(void);
static void FFT_BuildHannWindow(void);
static float FFT_GetMeanAndRange(const uint16_t *adc_data);
static void FFT_CalculateTimeDomainValues(const uint16_t *adc_data, float mean_code);
static void FFT_PrepareInput(const uint16_t *adc_data, float mean_code);
static void FFT_BitReverse(float *real, float *imag);
static void FFT_Execute(float *real, float *imag);
static void FFT_BuildMagnitudeSpectrum(void);
static float FFT_InterpolatePeakFrequency(uint16_t peak_bin);
static uint8_t FFT_CollectCandidates(void);
static uint8_t FFT_IsBinNearCandidate(uint16_t bin, uint8_t count);
static uint8_t FFT_FindFundamentalCandidate(uint8_t candidate_count);
static uint8_t FFT_GetHarmonicOrder(float frequency_hz, float fundamental_hz);
static uint8_t FFT_BuildFinalComponents(uint8_t candidate_count,
                                        uint8_t fundamental_index,
                                        const uint16_t *adc_data,
                                        float mean_code);
static uint8_t FFT_FitSelectedTones(const uint16_t *adc_data,
                                     float mean_code,
                                     uint8_t component_count);
static uint8_t FFT_SolveLinearSystem(float matrix[7][7],
                                     float vector[7],
                                     float solution[7],
                                     uint8_t dimension);
static void FFT_CalculateTone(const uint16_t *adc_data,
                              float mean_code,
                              float frequency_hz,
                              float *amplitude_mv,
                              float *phase_rad);
static float FFT_NormalizePhase(float phase_rad);
static void FFT_SortComponentsByFrequency(void);

/* ==================== 公共接口 ==================== */
void FFT_Analysis_Init(void)
{
    memset(g_fft_real, 0, sizeof(g_fft_real));
    memset(g_fft_imag, 0, sizeof(g_fft_imag));
    memset(g_fft_magnitude_mv, 0, sizeof(g_fft_magnitude_mv));
    memset(g_candidates, 0, sizeof(g_candidates));

    FFT_BuildHannWindow();
    FFT_ClearResult();
}

uint8_t FFT_Analysis_Process(const uint16_t *adc_data, uint16_t length)
{
    float mean_code;
    uint8_t candidate_count;
    uint8_t fundamental_index;

    if ((adc_data == 0) || (length != FFT_ANALYSIS_POINT_COUNT))
    {
        FFT_ClearResult();
        return 0U;
    }

    /* 每帧先清空幅值调试量，避免上一帧残留。 */
    {
        uint8_t debug_index;
        for (debug_index = 0U; debug_index < FFT_MAX_COMPONENTS; debug_index++)
        {
            g_fft_debug_adc_component_mvpk[debug_index] = 0.0f;
            g_fft_debug_input_component_mvpk[debug_index] = 0.0f;
        }
    }

    /* 1. 统计 ADC 一帧数据；同时给调试 Watch 留最小/最大/平均值。 */
    mean_code = FFT_GetMeanAndRange(adc_data);

    /* 如果 ADC 已经明显削顶，算法仍继续运行，但可以从 Watch 中直接看出来。 */
    g_fft_debug_adc_mean = mean_code;

    /* 2. 去直流 + Hann 窗。 */
    FFT_PrepareInput(adc_data, mean_code);

    /* 3. 4096 点 FFT。 */
    FFT_Execute(g_fft_real, g_fft_imag);

    /* 4. 生成单边幅度谱。 */
    FFT_BuildMagnitudeSpectrum();

    FFT_ClearResult();
    g_fft_result.frequency_resolution_hz =
        FFT_ANALYSIS_SAMPLE_RATE_HZ / (float)FFT_ANALYSIS_POINT_COUNT;

    /*
     * 5. 直接用这一帧 4096 点 ADC 原始数据计算真有效值和峰峰值。
     *    - RMS：先减去本帧平均值，去除约 1.65V 的直流偏置；
     *    - Upp：直接使用本帧 ADC 最大值 - 最小值；
     *    - 两者统一除以前端实际增益，折算回装置输入端。
     * 这部分与 FFT 幅值校准相互独立，不乘 1.63 / 1.66。
     */
    FFT_CalculateTimeDomainValues(adc_data, mean_code);

    /* 6. 多找几个候选峰，不直接把“最大的峰”当基波。 */
    candidate_count = FFT_CollectCandidates();
    if (candidate_count == 0U)
    {
        return 0U;
    }

    /* 6. 利用题目“基波 + 整数次谐波”的已知条件判断基频。 */
    fundamental_index = FFT_FindFundamentalCandidate(candidate_count);

    /* 7. 筛出最多 3 个真正分量，并在最终频率处计算幅值和相位。 */
    if (FFT_BuildFinalComponents(candidate_count,
                                 fundamental_index,
                                 adc_data,
                                 mean_code) == 0U)
    {
        return 0U;
    }

    FFT_SortComponentsByFrequency();

    /* 调试数组按最终频率顺序同步，方便 Keil Watch 直接对照 component[0..2]。 */
    {
        uint8_t debug_index;
        for (debug_index = 0U; debug_index < g_fft_result.component_count; debug_index++)
        {
            g_fft_debug_input_component_mvpk[debug_index] =
                g_fft_result.component[debug_index].amplitude_mv;
            g_fft_debug_adc_component_mvpk[debug_index] =
                g_fft_result.component[debug_index].amplitude_mv *
                FFT_FRONTEND_GAIN / FFT_AMPLITUDE_CORRECTION;
        }
    }

    /*
     * 实测幅值校准：
     * component[0] = 基波，乘 1.63；
     * component[1] = 谐波1，乘 1.66；
     * component[2] = 谐波2，不修改。
     *
     * 放在调试数组同步之后，保证 g_fft_debug_adc_component_mvpk[]
     * 仍表示算法直接从 ADC 拟合得到的原始幅值，方便后续继续排查。
     */
    if (g_fft_result.component_count >= 1U)
    {
        g_fft_result.component[0].amplitude_mv *= FFT_BASE_AMPLITUDE_CORRECTION;
    }

    if (g_fft_result.component_count >= 2U)
    {
        g_fft_result.component[1].amplitude_mv *= FFT_HARMONIC1_AMPLITUDE_CORRECTION;
    }

    /* component[0] 保证是基波。 */
    g_fft_result.fundamental_hz = g_fft_result.component[0].frequency_hz;
    g_fft_result.valid = 1U;

    return 1U;
}

float FFT_Analysis_GetMagnitudeMv(uint16_t bin_index)
{
    if (bin_index >= FFT_SPECTRUM_COUNT)
    {
        return 0.0f;
    }

    return g_fft_magnitude_mv[bin_index];
}

uint16_t FFT_Analysis_GetSpectrumBinCount(void)
{
    return FFT_SPECTRUM_COUNT;
}

/* ==================== ADC 数据预处理 ==================== */
static float FFT_GetMeanAndRange(const uint16_t *adc_data)
{
    uint16_t i;
    uint16_t min_value = 4095U;
    uint16_t max_value = 0U;
    uint32_t sum = 0U;

    for (i = 0U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        uint16_t value = adc_data[i];
        sum += value;

        if (value < min_value)
        {
            min_value = value;
        }
        if (value > max_value)
        {
            max_value = value;
        }
    }

    g_fft_debug_adc_min = min_value;
    g_fft_debug_adc_max = max_value;

    return (float)sum / (float)FFT_ANALYSIS_POINT_COUNT;
}

/*
 * 使用 ADC 一帧原始数据计算时域真有效值与峰峰值。
 *
 * 注意：
 * 1. ADC 输入带有约 1.65V 直流偏置，因此 RMS 必须先减去 mean_code；
 * 2. 峰峰值不受直流偏置影响，直接用 max-min；
 * 3. 结果统一按 FFT_FRONTEND_GAIN 折算到装置输入端；
 * 4. 不使用 FFT_BASE_AMPLITUDE_CORRECTION / FFT_HARMONIC1_AMPLITUDE_CORRECTION，
 *    防止把频域单分量校准系数错误套到时域总波形上。
 */
static void FFT_CalculateTimeDomainValues(const uint16_t *adc_data, float mean_code)
{
    uint16_t i;
    float square_sum = 0.0f;
    const float code_to_input_mv =
        FFT_ADC_REFERENCE_MV /
        FFT_ADC_FULL_SCALE /
        FFT_FRONTEND_GAIN;

    for (i = 0U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        float ac_code = (float)adc_data[i] - mean_code;
        square_sum += ac_code * ac_code;
    }

    g_fft_result.rms_mv =
        sqrtf(square_sum / (float)FFT_ANALYSIS_POINT_COUNT) *
        code_to_input_mv;

    g_fft_result.peak_to_peak_mv =
        ((float)g_fft_debug_adc_max - (float)g_fft_debug_adc_min) *
        code_to_input_mv;
}

static void FFT_BuildHannWindow(void)
{
    uint16_t i;

    g_hann_sum = 0.0f;

    for (i = 0U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        float angle = 2.0f * FFT_PI * (float)i /
                      (float)(FFT_ANALYSIS_POINT_COUNT - 1U);
        float window = 0.5f - 0.5f * cosf(angle);

        g_hann_window[i] = window;
        g_hann_sum += window;
    }
}

static void FFT_PrepareInput(const uint16_t *adc_data, float mean_code)
{
    uint16_t i;

    for (i = 0U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        g_fft_real[i] = ((float)adc_data[i] - mean_code) * g_hann_window[i];
        g_fft_imag[i] = 0.0f;
    }
}

/* ==================== 基 2 FFT ==================== */
static void FFT_BitReverse(float *real, float *imag)
{
    uint16_t i;
    uint16_t j = 0U;

    for (i = 1U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        uint16_t bit = FFT_ANALYSIS_POINT_COUNT >> 1U;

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

static void FFT_Execute(float *real, float *imag)
{
    uint16_t length;

    FFT_BitReverse(real, imag);

    for (length = 2U; length <= FFT_ANALYSIS_POINT_COUNT; length <<= 1U)
    {
        uint16_t half_length = length >> 1U;
        float angle = -2.0f * FFT_PI / (float)length;
        float step_cos = cosf(angle);
        float step_sin = sinf(angle);
        uint16_t block_start;

        for (block_start = 0U;
             block_start < FFT_ANALYSIS_POINT_COUNT;
             block_start = (uint16_t)(block_start + length))
        {
            float w_cos = 1.0f;
            float w_sin = 0.0f;
            uint16_t j;

            for (j = 0U; j < half_length; j++)
            {
                uint16_t even_index = (uint16_t)(block_start + j);
                uint16_t odd_index = (uint16_t)(even_index + half_length);
                float odd_real = real[odd_index] * w_cos
                               - imag[odd_index] * w_sin;
                float odd_imag = real[odd_index] * w_sin
                               + imag[odd_index] * w_cos;
                float even_real = real[even_index];
                float even_imag = imag[even_index];
                float next_w_cos;
                float next_w_sin;

                real[even_index] = even_real + odd_real;
                imag[even_index] = even_imag + odd_imag;
                real[odd_index] = even_real - odd_real;
                imag[odd_index] = even_imag - odd_imag;

                next_w_cos = w_cos * step_cos - w_sin * step_sin;
                next_w_sin = w_cos * step_sin + w_sin * step_cos;
                w_cos = next_w_cos;
                w_sin = next_w_sin;

                /* 防止长递推以后 |W| 偏离 1。 */
                if (((j + 1U) % FFT_TWIDDLE_RENORMALIZE_STEP) == 0U)
                {
                    float norm = sqrtf(w_cos * w_cos + w_sin * w_sin);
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

/* ==================== 幅度谱和频率插值 ==================== */
static void FFT_BuildMagnitudeSpectrum(void)
{
    uint16_t i;
    const float code_to_mv = FFT_ADC_REFERENCE_MV /
                             FFT_ADC_FULL_SCALE /
                             FFT_FRONTEND_GAIN *
                             FFT_AMPLITUDE_CORRECTION;
    const float scale = 2.0f / g_hann_sum;

    g_fft_magnitude_mv[0] = 0.0f;

    for (i = 1U; i <= FFT_HALF_COUNT; i++)
    {
        float re = g_fft_real[i];
        float im = g_fft_imag[i];
        float amplitude_code = sqrtf(re * re + im * im) * scale;

        g_fft_magnitude_mv[i] = amplitude_code * code_to_mv;
    }
}

static float FFT_InterpolatePeakFrequency(uint16_t peak_bin)
{
    float delta = 0.0f;
    float bin_hz = FFT_ANALYSIS_SAMPLE_RATE_HZ /
                   (float)FFT_ANALYSIS_POINT_COUNT;

    if ((peak_bin > 0U) && (peak_bin < FFT_HALF_COUNT))
    {
        float left = g_fft_magnitude_mv[peak_bin - 1U];
        float center = g_fft_magnitude_mv[peak_bin];
        float right = g_fft_magnitude_mv[peak_bin + 1U];

        if ((left > 0.000001f) &&
            (center > 0.000001f) &&
            (right > 0.000001f))
        {
            /* Hann 窗配合对数幅值三点抛物线插值，简单、稳定、计算量小。 */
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

    return ((float)peak_bin + delta) * bin_hz;
}

/* ==================== 候选谱峰 ==================== */
static uint8_t FFT_IsBinNearCandidate(uint16_t bin, uint8_t count)
{
    uint8_t i;

    for (i = 0U; i < count; i++)
    {
        uint16_t selected = g_candidates[i].bin;
        uint16_t difference = (bin >= selected) ?
                              (uint16_t)(bin - selected) :
                              (uint16_t)(selected - bin);

        if (difference <= FFT_PEAK_GUARD_BINS)
        {
            return 1U;
        }
    }

    return 0U;
}

static uint8_t FFT_CollectCandidates(void)
{
    float bin_hz = FFT_ANALYSIS_SAMPLE_RATE_HZ /
                   (float)FFT_ANALYSIS_POINT_COUNT;
    uint16_t first_bin = (uint16_t)(FFT_ANALYSIS_MIN_FREQ_HZ / bin_hz);
    uint16_t last_bin = (uint16_t)(FFT_SEARCH_MAX_FREQ_HZ / bin_hz) + 1U;
    float strongest = 0.0f;
    float threshold;
    uint16_t bin;
    uint8_t count = 0U;

    memset(g_candidates, 0, sizeof(g_candidates));

    if (first_bin < 1U)
    {
        first_bin = 1U;
    }
    if (last_bin >= FFT_HALF_COUNT)
    {
        last_bin = FFT_HALF_COUNT - 1U;
    }

    for (bin = first_bin; bin <= last_bin; bin++)
    {
        if (g_fft_magnitude_mv[bin] > strongest)
        {
            strongest = g_fft_magnitude_mv[bin];
        }
    }

    threshold = strongest * FFT_MIN_RELATIVE_PEAK_RATIO;
    if (threshold < FFT_MIN_ABSOLUTE_PEAK_MV)
    {
        threshold = FFT_MIN_ABSOLUTE_PEAK_MV;
    }

    while (count < FFT_MAX_CANDIDATES)
    {
        uint16_t best_bin = 0U;
        float best_amplitude = 0.0f;

        for (bin = first_bin; bin <= last_bin; bin++)
        {
            float current = g_fft_magnitude_mv[bin];

            if ((current < g_fft_magnitude_mv[bin - 1U]) ||
                (current < g_fft_magnitude_mv[bin + 1U]))
            {
                continue;
            }

            if (FFT_IsBinNearCandidate(bin, count) != 0U)
            {
                continue;
            }

            if (current > best_amplitude)
            {
                best_amplitude = current;
                best_bin = bin;
            }
        }

        if ((best_bin == 0U) || (best_amplitude < threshold))
        {
            break;
        }

        g_candidates[count].bin = best_bin;
        g_candidates[count].frequency_hz = FFT_InterpolatePeakFrequency(best_bin);
        g_candidates[count].spectrum_amplitude_mv = best_amplitude;
        count++;
    }

    return count;
}

/* ==================== 基波/谐波关系判断 ==================== */
static uint8_t FFT_GetHarmonicOrder(float frequency_hz, float fundamental_hz)
{
    float ratio;
    int order;

    if ((frequency_hz <= 0.0f) || (fundamental_hz <= 0.0f))
    {
        return 0U;
    }

    ratio = frequency_hz / fundamental_hz;
    order = (int)(ratio + 0.5f);

    if ((order < 1) || (order > (int)FFT_MAX_HARMONIC_ORDER))
    {
        return 0U;
    }

    if (fabsf(ratio - (float)order) > FFT_HARMONIC_RATIO_TOLERANCE)
    {
        return 0U;
    }

    return (uint8_t)order;
}

static uint8_t FFT_FindFundamentalCandidate(uint8_t candidate_count)
{
    uint8_t i;
    uint8_t best_index = 0U;
    uint8_t best_match_count = 0U;
    float best_score = 0.0f;

    for (i = 0U; i < candidate_count; i++)
    {
        uint8_t j;
        uint8_t match_count = 1U;
        float score = g_candidates[i].spectrum_amplitude_mv;
        float f0 = g_candidates[i].frequency_hz;

        for (j = 0U; j < candidate_count; j++)
        {
            uint8_t order;

            if (j == i)
            {
                continue;
            }

            order = FFT_GetHarmonicOrder(g_candidates[j].frequency_hz, f0);
            if (order >= 2U)
            {
                match_count++;
                score += g_candidates[j].spectrum_amplitude_mv;
            }
        }

        /* 先比较能解释几个分量；数量相同再比较总幅值。 */
        if ((match_count > best_match_count) ||
            ((match_count == best_match_count) && (score > best_score)))
        {
            best_match_count = match_count;
            best_score = score;
            best_index = i;
        }
    }

    /*
     * 如果没有任何候选能解释另一个谐波，退化为“最低频候选”。
     * 题目正常输入应包含至少一个谐波，这个分支主要用于调试异常输入。
     */
    if (best_match_count < 2U)
    {
        float lowest = g_candidates[0].frequency_hz;
        best_index = 0U;

        for (i = 1U; i < candidate_count; i++)
        {
            if (g_candidates[i].frequency_hz < lowest)
            {
                lowest = g_candidates[i].frequency_hz;
                best_index = i;
            }
        }
    }

    return best_index;
}

static uint8_t FFT_BuildFinalComponents(uint8_t candidate_count,
                                        uint8_t fundamental_index,
                                        const uint16_t *adc_data,
                                        float mean_code)
{
    uint8_t i;
    uint8_t selected_indices[FFT_MAX_COMPONENTS] = {0U, 0U, 0U};
    uint8_t selected_orders[FFT_MAX_COMPONENTS] = {0U, 0U, 0U};
    uint8_t selected_count = 0U;
    float base_candidate_hz = g_candidates[fundamental_index].frequency_hz;
    float weighted_base_sum = 0.0f;
    float weight_sum = 0.0f;

    /* 先放入基波候选。 */
    selected_indices[0] = fundamental_index;
    selected_orders[0] = 1U;
    selected_count = 1U;

    /*
     * 再从候选中选择与基波满足整数倍关系的谐波。
     * 若超过两个，优先保留幅值更大的两个。
     */
    for (i = 0U; i < candidate_count; i++)
    {
        uint8_t order;

        if (i == fundamental_index)
        {
            continue;
        }

        order = FFT_GetHarmonicOrder(g_candidates[i].frequency_hz,
                                     base_candidate_hz);
        if (order < 2U)
        {
            continue;
        }

        if (selected_count < FFT_MAX_COMPONENTS)
        {
            selected_indices[selected_count] = i;
            selected_orders[selected_count] = order;
            selected_count++;
        }
        else
        {
            /* 找到当前两个谐波中较弱的那个，必要时替换。 */
            uint8_t weakest_slot = 1U;
            uint8_t slot;

            for (slot = 2U; slot < FFT_MAX_COMPONENTS; slot++)
            {
                if (g_candidates[selected_indices[slot]].spectrum_amplitude_mv <
                    g_candidates[selected_indices[weakest_slot]].spectrum_amplitude_mv)
                {
                    weakest_slot = slot;
                }
            }

            if (g_candidates[i].spectrum_amplitude_mv >
                g_candidates[selected_indices[weakest_slot]].spectrum_amplitude_mv)
            {
                selected_indices[weakest_slot] = i;
                selected_orders[weakest_slot] = order;
            }
        }
    }

    /*
     * 用每个谐波反推一次基频并做简单加权平均。
     * 这一步计算量很小，但比只用某一个峰更稳。
     */
    for (i = 0U; i < selected_count; i++)
    {
        float amplitude = g_candidates[selected_indices[i]].spectrum_amplitude_mv;
        float weight = amplitude * amplitude + 0.01f;
        float base_from_this = g_candidates[selected_indices[i]].frequency_hz /
                               (float)selected_orders[i];

        weighted_base_sum += base_from_this * weight;
        weight_sum += weight;
    }

    if (weight_sum <= 0.0f)
    {
        return 0U;
    }

    g_fft_result.fundamental_hz = weighted_base_sum / weight_sum;
    g_fft_result.component_count = selected_count;

    /*
     * 先只确定最终频率和谐波次数。
     * 幅值/相位不再逐个单独相关，而是在下一步把 1~3 个正弦分量一起拟合。
     * 这样可减少多音信号彼此泄漏造成的幅值偏差。
     */
    for (i = 0U; i < selected_count; i++)
    {
        g_fft_result.component[i].frequency_hz =
            g_fft_result.fundamental_hz * (float)selected_orders[i];
        g_fft_result.component[i].amplitude_mv = 0.0f;
        g_fft_result.component[i].phase_rad = 0.0f;
        g_fft_result.component[i].harmonic_order = selected_orders[i];
    }

    /*
     * 用联合最小二乘一次求出所有分量的幅值和相位。
     * 若数值求解异常，则退回原来的单频相关，保证工程仍可工作。
     */
    if (FFT_FitSelectedTones(adc_data, mean_code, selected_count) == 0U)
    {
        for (i = 0U; i < selected_count; i++)
        {
            FFT_CalculateTone(adc_data,
                              mean_code,
                              g_fft_result.component[i].frequency_hz,
                              &g_fft_result.component[i].amplitude_mv,
                              &g_fft_result.component[i].phase_rad);
        }
    }

    return selected_count;
}

/* ==================== 多分量联合最小二乘幅值/相位 ==================== */
static uint8_t FFT_FitSelectedTones(const uint16_t *adc_data,
                                     float mean_code,
                                     uint8_t component_count)
{
    /*
     * 模型：
     * y[n] = d + C1*cos(w1*n) + S1*sin(w1*n)
     *          + C2*cos(w2*n) + S2*sin(w2*n) + ...
     *
     * 题目最多 3 个频率分量，所以未知数最多：1 + 2*3 = 7 个。
     * 频率由 FFT 已经确定，这里只线性求幅值/相位，计算量和风险都较小。
     */
    float normal_matrix[7][7] = {{0.0f}};
    float normal_vector[7] = {0.0f};
    float solution[7] = {0.0f};
    float osc_cos[FFT_MAX_COMPONENTS] = {1.0f, 1.0f, 1.0f};
    float osc_sin[FFT_MAX_COMPONENTS] = {0.0f, 0.0f, 0.0f};
    float step_cos[FFT_MAX_COMPONENTS] = {0.0f, 0.0f, 0.0f};
    float step_sin[FFT_MAX_COMPONENTS] = {0.0f, 0.0f, 0.0f};
    uint8_t dimension;
    uint8_t k;
    uint16_t n;

    if ((adc_data == 0) ||
        (component_count == 0U) ||
        (component_count > FFT_MAX_COMPONENTS))
    {
        return 0U;
    }

    dimension = (uint8_t)(1U + 2U * component_count);

    /* 每个目标频率只计算一次步进旋转因子。 */
    for (k = 0U; k < component_count; k++)
    {
        float angle = 2.0f * FFT_PI *
                      g_fft_result.component[k].frequency_hz /
                      FFT_ANALYSIS_SAMPLE_RATE_HZ;
        step_cos[k] = cosf(angle);
        step_sin[k] = sinf(angle);
    }

    for (n = 0U; n < FFT_ANALYSIS_POINT_COUNT; n++)
    {
        float basis[7] = {0.0f};
        float sample = (float)adc_data[n] - mean_code;
        uint8_t row;
        uint8_t col;

        basis[0] = 1.0f;

        for (k = 0U; k < component_count; k++)
        {
            basis[1U + 2U * k] = osc_cos[k];
            basis[2U + 2U * k] = osc_sin[k];
        }

        /* 构造正规方程 X^T X 和 X^T y。 */
        for (row = 0U; row < dimension; row++)
        {
            normal_vector[row] += basis[row] * sample;

            for (col = row; col < dimension; col++)
            {
                normal_matrix[row][col] += basis[row] * basis[col];
            }
        }

        /* 用递推更新下一采样点的 sin/cos，避免每点调用 sinf/cosf。 */
        for (k = 0U; k < component_count; k++)
        {
            float next_cos = osc_cos[k] * step_cos[k] -
                             osc_sin[k] * step_sin[k];
            float next_sin = osc_cos[k] * step_sin[k] +
                             osc_sin[k] * step_cos[k];

            osc_cos[k] = next_cos;
            osc_sin[k] = next_sin;

            if (((n + 1U) % 256U) == 0U)
            {
                float norm = sqrtf(osc_cos[k] * osc_cos[k] +
                                   osc_sin[k] * osc_sin[k]);
                if (norm > 0.000001f)
                {
                    osc_cos[k] /= norm;
                    osc_sin[k] /= norm;
                }
            }
        }
    }

    /* 补全对称矩阵下三角。 */
    {
        uint8_t row;
        uint8_t col;
        for (row = 0U; row < dimension; row++)
        {
            for (col = 0U; col < row; col++)
            {
                normal_matrix[row][col] = normal_matrix[col][row];
            }
        }
    }

    if (FFT_SolveLinearSystem(normal_matrix,
                              normal_vector,
                              solution,
                              dimension) == 0U)
    {
        return 0U;
    }

    for (k = 0U; k < component_count; k++)
    {
        float coefficient_cos = solution[1U + 2U * k];
        float coefficient_sin = solution[2U + 2U * k];
        float amplitude_code = sqrtf(coefficient_cos * coefficient_cos +
                                     coefficient_sin * coefficient_sin);
        float adc_amplitude_mv = amplitude_code *
                                 FFT_ADC_REFERENCE_MV /
                                 FFT_ADC_FULL_SCALE;
        float input_amplitude_mv = adc_amplitude_mv /
                                   FFT_FRONTEND_GAIN *
                                   FFT_AMPLITUDE_CORRECTION;

        g_fft_result.component[k].amplitude_mv = input_amplitude_mv;

        /*
         * C*cos(wt)+S*sin(wt) = A*sin(wt+phi)
         * 因此 C=A*sin(phi), S=A*cos(phi)。
         */
        g_fft_result.component[k].phase_rad =
            FFT_NormalizePhase(atan2f(coefficient_cos, coefficient_sin));

        g_fft_debug_adc_component_mvpk[k] = adc_amplitude_mv;
        g_fft_debug_input_component_mvpk[k] = input_amplitude_mv;
    }

    return 1U;
}

static uint8_t FFT_SolveLinearSystem(float matrix[7][7],
                                     float vector[7],
                                     float solution[7],
                                     uint8_t dimension)
{
    uint8_t pivot;

    /* 维数最多 7，直接用带部分主元的高斯消元即可。 */
    for (pivot = 0U; pivot < dimension; pivot++)
    {
        uint8_t row;
        uint8_t best_row = pivot;
        float best_value = fabsf(matrix[pivot][pivot]);

        for (row = (uint8_t)(pivot + 1U); row < dimension; row++)
        {
            float value = fabsf(matrix[row][pivot]);
            if (value > best_value)
            {
                best_value = value;
                best_row = row;
            }
        }

        if (best_value < 0.000001f)
        {
            return 0U;
        }

        if (best_row != pivot)
        {
            uint8_t col;
            float temp;

            for (col = 0U; col < dimension; col++)
            {
                temp = matrix[pivot][col];
                matrix[pivot][col] = matrix[best_row][col];
                matrix[best_row][col] = temp;
            }

            temp = vector[pivot];
            vector[pivot] = vector[best_row];
            vector[best_row] = temp;
        }

        for (row = (uint8_t)(pivot + 1U); row < dimension; row++)
        {
            uint8_t col;
            float factor = matrix[row][pivot] / matrix[pivot][pivot];

            matrix[row][pivot] = 0.0f;
            for (col = (uint8_t)(pivot + 1U); col < dimension; col++)
            {
                matrix[row][col] -= factor * matrix[pivot][col];
            }
            vector[row] -= factor * vector[pivot];
        }
    }

    /* 回代。 */
    {
        int row;
        for (row = (int)dimension - 1; row >= 0; row--)
        {
            uint8_t col;
            float value = vector[row];

            for (col = (uint8_t)(row + 1); col < dimension; col++)
            {
                value -= matrix[row][col] * solution[col];
            }

            if (fabsf(matrix[row][row]) < 0.000001f)
            {
                return 0U;
            }

            solution[row] = value / matrix[row][row];
        }
    }

    return 1U;
}

/* ==================== 最终幅值/相位：只做一次单频相关 ==================== */
static void FFT_CalculateTone(const uint16_t *adc_data,
                              float mean_code,
                              float frequency_hz,
                              float *amplitude_mv,
                              float *phase_rad)
{
    uint16_t i;
    float sum_cos = 0.0f;
    float sum_sin = 0.0f;
    float phase_step = 2.0f * FFT_PI * frequency_hz /
                       FFT_ANALYSIS_SAMPLE_RATE_HZ;
    float step_cos = cosf(phase_step);
    float step_sin = sinf(phase_step);
    float osc_cos = 1.0f;
    float osc_sin = 0.0f;

    for (i = 0U; i < FFT_ANALYSIS_POINT_COUNT; i++)
    {
        float sample = ((float)adc_data[i] - mean_code) * g_hann_window[i];
        float next_cos;
        float next_sin;

        /* 与 exp(-j*w*n) 做相关。 */
        sum_cos += sample * osc_cos;
        sum_sin -= sample * osc_sin;

        next_cos = osc_cos * step_cos - osc_sin * step_sin;
        next_sin = osc_cos * step_sin + osc_sin * step_cos;
        osc_cos = next_cos;
        osc_sin = next_sin;

        if (((i + 1U) % 256U) == 0U)
        {
            float norm = sqrtf(osc_cos * osc_cos + osc_sin * osc_sin);
            if (norm > 0.000001f)
            {
                osc_cos /= norm;
                osc_sin /= norm;
            }
        }
    }

    if (amplitude_mv != 0)
    {
        float amplitude_code =
            (2.0f / g_hann_sum) * sqrtf(sum_cos * sum_cos + sum_sin * sum_sin);

        *amplitude_mv = amplitude_code *
                        FFT_ADC_REFERENCE_MV /
                        FFT_ADC_FULL_SCALE /
                        FFT_FRONTEND_GAIN *
                        FFT_AMPLITUDE_CORRECTION;
    }

    if (phase_rad != 0)
    {
        /*
         * 对 A*sin(wt+phi)，正频率复相关相角约为 phi - pi/2，
         * 所以加 pi/2 恢复正弦定义下的相位。
         */
        *phase_rad = FFT_NormalizePhase(atan2f(sum_sin, sum_cos) + FFT_PI / 2.0f);
    }
}

static float FFT_NormalizePhase(float phase_rad)
{
    while (phase_rad > FFT_PI)
    {
        phase_rad -= 2.0f * FFT_PI;
    }

    while (phase_rad < -FFT_PI)
    {
        phase_rad += 2.0f * FFT_PI;
    }

    return phase_rad;
}

static void FFT_SortComponentsByFrequency(void)
{
    uint8_t i;
    uint8_t j;

    for (i = 0U; i < g_fft_result.component_count; i++)
    {
        for (j = (uint8_t)(i + 1U); j < g_fft_result.component_count; j++)
        {
            if (g_fft_result.component[j].frequency_hz <
                g_fft_result.component[i].frequency_hz)
            {
                FFT_Component temp = g_fft_result.component[i];
                g_fft_result.component[i] = g_fft_result.component[j];
                g_fft_result.component[j] = temp;
            }
        }
    }
}

static void FFT_ClearResult(void)
{
    uint8_t i;

    g_fft_result.valid = 0U;
    g_fft_result.component_count = 0U;
    g_fft_result.frequency_resolution_hz =
        FFT_ANALYSIS_SAMPLE_RATE_HZ / (float)FFT_ANALYSIS_POINT_COUNT;
    g_fft_result.fundamental_hz = 0.0f;
    g_fft_result.rms_mv = 0.0f;
    g_fft_result.peak_to_peak_mv = 0.0f;

    for (i = 0U; i < FFT_MAX_COMPONENTS; i++)
    {
        g_fft_result.component[i].frequency_hz = 0.0f;
        g_fft_result.component[i].amplitude_mv = 0.0f;
        g_fft_result.component[i].phase_rad = 0.0f;
        g_fft_result.component[i].harmonic_order = 0U;
    }
}
