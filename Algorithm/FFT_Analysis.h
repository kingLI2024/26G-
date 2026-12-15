#ifndef __FFT_ANALYSIS_H
#define __FFT_ANALYSIS_H

#include <stdint.h>

/*
 ******************************************************************************
 * @file    FFT_Analysis.h
 * @brief   2026 电赛 G 题：基础稳定版频域分析模块
 *
 * 设计原则：
 * 1. 先保证“数值大体正确、结构容易排错”，暂不堆复杂的高精度算法。
 * 2. ADC 每次 DMA 采满 4096 点后再做一次 FFT，处理期间不覆盖采样缓冲区。
 * 3. FFT 只负责：去直流、加窗、找谱峰、判断基波/谐波、计算频率/幅值/相位。
 * 4. 题目明确输入 = 基波 + 1 或 2 个谐波，因此利用“整数倍谐波关系”提高抗误判能力。
 * 5. 后续若要进一步提速，可换 CMSIS-DSP arm_rfft_fast_f32；当前不大改工程。
 ******************************************************************************
 */

/* ==================== 采样和 FFT 基本参数 ==================== */
#define FFT_ANALYSIS_POINT_COUNT          4096U

/*
 * 当前 TIM3 理论触发率：84 MHz / 60 = 1.4 MSPS。
 * 后续实测若存在固定时钟比例误差，只改 FFT_SAMPLE_RATE_CORRECTION 即可。
 */
#define FFT_SAMPLE_RATE_CORRECTION        1.000000f
#define FFT_ANALYSIS_SAMPLE_RATE_HZ       (1400000.0f * FFT_SAMPLE_RATE_CORRECTION)

#define FFT_ANALYSIS_MIN_FREQ_HZ          10000.0f
#define FFT_ANALYSIS_MAX_FREQ_HZ          500000.0f

/*
 * 仅用于 FFT 搜峰时留出边界余量。
 * 题目有效范围和串口屏频谱显示范围仍然保持 500 kHz，不受影响。
 */
#define FFT_SEARCH_MAX_FREQ_HZ            550000.0f

/* ==================== ADC / 模拟前端参数 ==================== */
#define FFT_ADC_REFERENCE_MV              3300.0f
#define FFT_ADC_FULL_SCALE                4095.0f

/*
 * 当前按“模拟前端实际增益 = 7 倍”进行输入端幅值换算。
 * 注意：该值必须与真实硬件一致；若硬件仍是 6 倍，这里写 7 会让显示值进一步变小。
 */
#define FFT_FRONTEND_GAIN                 7.0f

/* 后续用标准信号源做系统幅值标定时再修改。 */
#define FFT_AMPLITUDE_CORRECTION          1.000000f

/*
 * 当前实测校准系数。
 * 只对最终识别出的“基波”和“谐波1”幅值做修正，
 * 不改变频率识别、FFT谱峰搜索、ADC原始数据和谐波2。
 */
#define FFT_BASE_AMPLITUDE_CORRECTION     1.10f
#define FFT_HARMONIC1_AMPLITUDE_CORRECTION 1.10f

/* ==================== 结果数量 ==================== */
#define FFT_MAX_COMPONENTS                3U

/* 单个频率分量 */
typedef struct
{
    float frequency_hz;      /* 分量频率，Hz */
    float amplitude_mv;      /* 输入端峰值幅度，mVpk（已除以前端增益） */
    float phase_rad;         /* 相位，rad；定义为 A*sin(2*pi*f*t + phase) */
    uint8_t harmonic_order;  /* 1=基波，2=二次谐波，3=三次谐波…… */
} FFT_Component;

/* 一帧分析结果 */
typedef struct
{
    uint8_t valid;                         /* 1=有效 */
    uint8_t component_count;               /* 1~3 */
    float frequency_resolution_hz;         /* Fs/N，当前约 341.8 Hz */
    float fundamental_hz;                  /* 基频 */
    float rms_mv;                          /* ADC时域真有效值，折算到输入端，mVrms */
    float peak_to_peak_mv;                 /* ADC时域峰峰值，折算到输入端，mVpp */
    FFT_Component component[FFT_MAX_COMPONENTS];
} FFT_AnalysisResult;

extern FFT_AnalysisResult g_fft_result;

/* 调试变量：可直接放进 Keil Watch，判断 ADC 是否削顶/偏置异常。 */
extern volatile uint16_t g_fft_debug_adc_min;
extern volatile uint16_t g_fft_debug_adc_max;
extern volatile float g_fft_debug_adc_mean;

/*
 * 幅值调试量：用于区分“FFT幅值算法问题”和“模拟前端实际增益/频响问题”。
 * adc_component_mvpk：ADC 引脚处各分量峰值（尚未除以前端增益）。
 * input_component_mvpk：折算到装置输入端后的各分量峰值。
 */
extern volatile float g_fft_debug_adc_component_mvpk[FFT_MAX_COMPONENTS];
extern volatile float g_fft_debug_input_component_mvpk[FFT_MAX_COMPONENTS];

void FFT_Analysis_Init(void);

/*
 * 输入一帧 ADC 原始数据。
 * 返回：1=成功找到有效频率分量；0=失败。
 */
uint8_t FFT_Analysis_Process(const uint16_t *adc_data, uint16_t length);

/* 获取正频率幅度谱某个 bin 的幅值，单位 mVpk。 */
float FFT_Analysis_GetMagnitudeMv(uint16_t bin_index);

/* 正频率谱点数：N/2 + 1。 */
uint16_t FFT_Analysis_GetSpectrumBinCount(void);

#endif
