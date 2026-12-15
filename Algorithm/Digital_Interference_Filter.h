#ifndef __DIGITAL_INTERFERENCE_FILTER_H
#define __DIGITAL_INTERFERENCE_FILTER_H

#include <stdint.h>

/*
 ******************************************************************************
 * @file    Digital_Interference_Filter.h
 * @brief   2026 G题第三问：纯数字双采样率单频干扰抑制模块
 *
 * 重要：
 * 1. 本模块是“新增模块”，不要求修改 FFT_Analysis.c/.h、FFT_Display.c/.h、
 *    LCD.c/.h、ADC、USART、TIM3、STOP、one/three 等现有函数。
 * 2. 当前工程主采样率 Fs1 = 1.4 MSPS。
 * 3. 建议第二采样率 Fs2 = 84MHz / 69 = 1.217391304 MSPS
 *    （TIM3 PSC=0、ARR=68），其 Nyquist 约 608.7 kHz，仍覆盖题目 0~500 kHz。
 * 4. 两个采样率下，真正的 10~500kHz 被测分量频率保持不变；
 *    >=1MHz 单频干扰发生混叠后，其“假频率”通常会随采样率变化。
 *    本模块利用这个特征识别干扰，再在 Fs1 原始帧中联合最小二乘估计并减去干扰。
 ******************************************************************************
 */

#ifdef __cplusplus
extern "C" {
#endif

#define DIF_POINT_COUNT                   4096U

/* 当前已经验证稳定的主采样率，不改。 */
#define DIF_PRIMARY_SAMPLE_RATE_HZ        1400000.0f

/*
 * 第二采样率：
 * TIM3_CLK = 84MHz
 * PSC = 0
 * ARR = 68
 * Fs2 = 84MHz / (68+1) = 1.217391304MHz
 */
#define DIF_SECONDARY_TIM3_ARR            68U
#define DIF_SECONDARY_SAMPLE_RATE_HZ      (84000000.0f / 69.0f)

/* 恢复当前原工程主采样率时 TIM3 ARR=59。 */
#define DIF_PRIMARY_TIM3_ARR              59U

/* 题目有效信号范围。 */
#define DIF_SIGNAL_MIN_HZ                 10000.0f
#define DIF_SIGNAL_MAX_HZ                 500000.0f

/* 给 500kHz 边界留一点识别余量；不改变原工程显示范围。 */
#define DIF_SIGNAL_MATCH_MAX_HZ           550000.0f

#define DIF_MAX_DESIRED_COMPONENTS        3U

typedef enum
{
    DIF_STATUS_OK = 0,                 /* 找到干扰并完成抑制 */
    DIF_STATUS_NO_INTERFERENCE = 1,    /* 未发现明显移动的单频干扰，原样输出 */
    DIF_STATUS_NO_PRIMARY_FRAME = 2,   /* 尚未存入 Fs1 主帧 */
    DIF_STATUS_NO_STABLE_SIGNAL = 3,   /* 两采样率之间没有找到稳定的被测谐波族 */
    DIF_STATUS_ALIAS_COLLISION = 4,    /* 干扰混叠与真实分量重合，纯数字法无法唯一分离 */
    DIF_STATUS_NUMERIC_ERROR = 5       /* 最小二乘求解异常 */
} DIF_Status;

typedef struct
{
    DIF_Status status;

    uint8_t valid;
    uint8_t interference_detected;
    uint8_t alias_collision;
    uint8_t desired_count;

    float desired_frequency_hz[DIF_MAX_DESIRED_COMPONENTS];

    /* 干扰在两个采样率下看到的“混叠频率”。 */
    float interference_alias_primary_hz;
    float interference_alias_secondary_hz;

    /* 在 ADC 引脚码值域估计到的干扰峰值幅度，仅用于调试。 */
    float interference_amplitude_code;

    /*
     * 0~1 的简单可信度指标：
     * 越接近1，说明“真实分量在两采样率下稳定、干扰峰发生明显移动”的特征越明显。
     */
    float confidence;
} DIF_Result;

/* 初始化内部工作区。上电调用一次即可。 */
void DIF_Init(void);

/*
 * 第一步：
 * 在当前原工程 Fs1=1.4MSPS 下采满 4096 点后调用。
 * 本函数会把 Fs1 原始帧复制到模块内部并做一次频谱分析。
 *
 * 注意：
 * - 不修改传入 adc_data；
 * - 不修改任何现有 FFT / 显示结果；
 * - 之后可以复用原 adcBuffer 去采第二帧。
 */
uint8_t DIF_StorePrimaryFrame(const uint16_t *adc_data, uint16_t length);

/*
 * 第二步：
 * 把 TIM3 暂时改成 ARR=68，按 Fs2=1.217391304MSPS 再采 4096 点，
 * 将第二帧传入本函数。
 *
 * 本函数会：
 * 1. 分析第二帧频谱；
 * 2. 找出两个采样率下“频率不动”的真实被测分量；
 *    既支持题目的“基波+谐波”，也支持调试时“只有一个真实正弦”；
 * 3. 找出“随采样率移动”的单频干扰混叠峰；
 * 4. 在 Fs1 原始帧中做联合最小二乘；
 * 5. 只减去干扰正弦分量，得到干净的 Fs1 数据。
 *
 * 处理完成后，用 DIF_GetFilteredPrimaryFrame() 获取干净数据，
 * 再交给你现有的 FFT_Analysis_Process() 即可。
 */
DIF_Status DIF_ProcessSecondaryFrame(const uint16_t *adc_data,
                                     uint16_t length,
                                     DIF_Result *result);

/*
 * 返回内部“Fs1 已滤波帧”。
 * 长度固定 4096。
 *
 * 这是 1.4MSPS 数据，所以可以直接送给原来的：
 * FFT_Analysis_Process(filtered, FFT_ANALYSIS_POINT_COUNT)
 * 原 FFT 的采样率、幅值校准、显示函数全部不用改。
 */
const uint16_t *DIF_GetFilteredPrimaryFrame(void);

/* 获取最近一次诊断结果。 */
const DIF_Result *DIF_GetLastResult(void);

#ifdef __cplusplus
}
#endif

#endif /* __DIGITAL_INTERFERENCE_FILTER_H */
