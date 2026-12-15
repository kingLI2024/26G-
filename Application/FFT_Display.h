#ifndef __FFT_DISPLAY_H
#define __FFT_DISPLAY_H

#include "FFT_Analysis.h"

/*
 ******************************************************************************
 * @file    FFT_Display.h
 * @brief   G题 FFT 结果 -> 7英寸陶晶驰串口屏显示模块
 *
 * 根据用户 26G.HMI 源工程确认：
 * s0 / objid=8  : 上方频谱区域
 * s1 / objid=9  : 下方时域波形区域（原工程已正常使用，不修改）
 * x0            : 基频，单位 kHz
 * x1            : ADC时域真有效值，单位 mVrms
 * x2            : ADC时域峰峰值，单位 mVpp
 * x3 / x4       : 谐波1/谐波2频率，单位 kHz
 * x5 / x6       : 谐波1/谐波2幅值，单位 mVpk
 * x7            : 基波幅值，单位 mVpk（用户已在 HMI 中新增）
 *
 * HMI小数位约定：
 * x0/x3/x4 的 vvs1 = 1（频率显示到 0.1 kHz）
 * x1/x2 保持用户现有整数显示设置（mVrms / mVpp）
 * x5/x6/x7 的 vvs1 = 1（幅值显示到 0.1 mVpk）
 ******************************************************************************
 */

#define FFT_SPECTRUM_WAVE_ID          8U
#define FFT_SPECTRUM_WAVE_CHANNEL     0U
#define FFT_SPECTRUM_DISPLAY_POINTS   800U
#define FFT_SPECTRUM_DISPLAY_MAX      145U

void FFT_Display_Init(void);
void FFT_Display_ShowResult(const FFT_AnalysisResult *result);

#endif
