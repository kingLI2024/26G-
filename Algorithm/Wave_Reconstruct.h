#ifndef __WAVE_RECONSTRUCT_H
#define __WAVE_RECONSTRUCT_H

#include <stdint.h>
#include "FFT_Analysis.h"

/*
 ******************************************************************************
 * @file    Wave_Reconstruct.h
 * @brief   根据现有 FFT 结果，在串口屏下方时域区域显示 1 个/3 个完整周期
 *
 * 本次修改原则：
 * 1. 不修改 FFT_Analysis.c/.h；
 * 2. 不修改 FFT_Display.c/.h；
 * 3. 不修改基波/谐波幅值修正、Urms、Upp；
 * 4. 不修改 LCD.c/.h、USART、ADC、DMA、TIM3、STOP；
 * 5. 只让原来的 one / three 两个按键显示真实 FFT 参数重构波形。
 ******************************************************************************
 */

#define WAVE_RECONSTRUCT_POINT_COUNT       800U
#define WAVE_RECONSTRUCT_MIN_VALUE         8U
#define WAVE_RECONSTRUCT_MAX_VALUE         142U

void Wave_Reconstruct_Init(void);
void Wave_Reconstruct_SetCycles(uint8_t cycles);
uint8_t Wave_Reconstruct_IsEnabled(void);
uint8_t Wave_Reconstruct_Show(const FFT_AnalysisResult *result);

#endif
