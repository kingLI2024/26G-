/* USER CODE BEGIN Header */
/**
  ******************************************************************************
  * @file           : main.c
  * @brief          : Main program body
  ******************************************************************************
  * @attention
  *
  * Copyright (c) 2026 STMicroelectronics.
  * All rights reserved.
  *
  * This software is licensed under terms that can be found in the LICENSE file
  * in the root directory of this software component.
  * If no LICENSE file comes with this software, it is provided AS-IS.
  *
  ******************************************************************************
  */
/* USER CODE END Header */
/* Includes ------------------------------------------------------------------*/
#include "main.h"
#include "adc.h"
#include "dma.h"
#include "tim.h"
#include "usart.h"
#include "gpio.h"

/* Private includes ----------------------------------------------------------*/
/* USER CODE BEGIN Includes */
#include "LCD.h"
#include "FFT_Analysis.h"
#include "FFT_Display.h"
#include "Wave_Reconstruct.h"
#include "Digital_Interference_Filter.h"
#include <string.h>
#include <stdio.h>
/* USER CODE END Includes */

/* Private typedef -----------------------------------------------------------*/
/* USER CODE BEGIN PTD */

/* USER CODE END PTD */

/* Private define ------------------------------------------------------------*/
/* USER CODE BEGIN PD */

/* USER CODE END PD */

/* Private macro -------------------------------------------------------------*/
/* USER CODE BEGIN PM */

/* USER CODE END PM */

/* Private variables ---------------------------------------------------------*/

/* USER CODE BEGIN PV */
/***********************************
ADC����
***********************************/
//ADC�ɼ���غ���
uint16_t adcBuffer[FFT_ANALYSIS_POINT_COUNT];
uint8_t uartTxBuffer[1024];
volatile uint8_t adcDataReady = 0;
uint8_t uartTxComplete = 1;

/* STOP按钮快速响应标志，只用于解决STOP触控延迟。 */
volatile uint8_t g_stop_request = 0;
static uint8_t g_adc_run_enabled = 1;

/*
 * 第三问新增采样状态：
 * 0 = 等待原来的 Fs1=1.4MSPS 主帧；
 * 1 = 等待临时 Fs2=1.217391MSPS 第二帧。
 *
 * 这里只新增调度变量，不改变旧的 adcBuffer / FFT / LCD 数据结构。
 */
static uint8_t g_dif_sample_stage = 0U;

/* 放到 Keil Watch 中可直接看干扰识别结果。 */
DIF_Result g_dif_result;

/*
 * 第三问只临时切 TIM3 ARR：
 * ARR=59 -> 1.4MSPS（原配置）
 * ARR=68 -> 1.217391MSPS（第二采样率）
 *
 * PSC、TRGO、ADC、DMA、tim.c 全部不改。
 */
static void ThirdQuestion_SetSampleARR(uint32_t arr)
{
    HAL_TIM_Base_Stop(&htim3);
    __HAL_TIM_SET_COUNTER(&htim3, 0U);
    __HAL_TIM_SET_AUTORELOAD(&htim3, arr);
    __HAL_TIM_CLEAR_FLAG(&htim3, TIM_FLAG_UPDATE);
}

// ADCת����ɻص�
void HAL_ADC_ConvCpltCallback(ADC_HandleTypeDef* hadc)
{
    if(hadc->Instance == ADC1)
    {
        // �������ݾ�����־
        /* 采满一帧后停止TIM3，保证FFT处理期间缓冲区不会继续被覆盖。 */
        HAL_TIM_Base_Stop(&htim3);
        adcDataReady = 1;
    }
}

// ===== 4. ��������������240�����ε� =====
void Send_Wave_Buffer(void)
{
    uint8_t wave_value = 0;
    //float voltage = 0;
    //char display_buf[32];
    
    // ���DMA�ɼ��Ƿ����
    if (adcDataReady == 1)
    {
        adcDataReady = 0;  // �����־
        
        // �������240����
        for (int i = 0; i < 1024; i++)
        {
            /* STOP在串口中断中置位，每发送一个点检查一次。 */
            if (g_stop_request != 0)
            {
                break;
            }
            // ADCֵӳ�䵽����(0~200)
            wave_value = (uint8_t)(adcBuffer[i] * 150 / 4095);
            // ���Ͳ��ε㣨���οؼ�IDΪ4��ͨ��0��
            HMI_send_wave(S0_ID, 0, wave_value);

            HAL_Delay(5);
        }
        
        // ���������ʾ
        if (g_stop_request == 0)
        {
        }
    }
}
//*********************************************************************************************************
char Uart_Buffer[20];
char Uart_Command[20];
int Uart_Index = 0;
volatile int collect_flag = 0;
// �����жϻص�
void HAL_UART_RxCpltCallback(UART_HandleTypeDef *huart) {
    if (huart->Instance == USART1) {
        uint8_t byte = Uart_Buffer[Uart_Index];

        if (byte == 0xFF) {
            /*
             * 陶晶驰命令以FF结束。这里马上重新开启下一字节接收，
             * 不能等主循环处理完命令后再开启，否则主程序在发送波形时
             * STOP按钮会有几秒的延迟。
             */
            if (Uart_Index > 0) {
                Uart_Buffer[Uart_Index] = '\0';

                /*
                 * RESET复位命令：串口屏发送 "reset" 后立即执行MCU软件复位。
                 * 直接在串口接收完成处处理，避免当前正在发送波形时等待主循环。
                 * 不修改STOP、one/three、FFT、数字滤波和数值显示逻辑。
                 */
                if (strcmp(Uart_Buffer, "reset") == 0) {
                    NVIC_SystemReset();
                }
                /* STOP具有最高优先级：即使当前正在处理one/three也立即置标志。 */
                else if (strcmp(Uart_Buffer, "stop") == 0) {
                    g_stop_request = 1;
                }
                else if (collect_flag == 0) {
                    /* 普通命令复制到独立缓冲区，避免下一帧串口数据覆盖它。 */
                    strncpy(Uart_Command, Uart_Buffer, sizeof(Uart_Command) - 1);
                    Uart_Command[sizeof(Uart_Command) - 1] = '\0';
                    collect_flag = 1;
                }
            }

            memset(Uart_Buffer, 0, sizeof(Uart_Buffer));
            Uart_Index = 0;
            HAL_UART_Receive_IT(&huart1, (uint8_t*)&Uart_Buffer[0], 1);
            return;
        }
        else {
            if (Uart_Index < sizeof(Uart_Buffer) - 1) {
                Uart_Index++;
            }
            else {
                /* 接收异常时丢弃这一帧，防止数组越界。 */
                memset(Uart_Buffer, 0, sizeof(Uart_Buffer));
                Uart_Index = 0;
            }
        }

        HAL_UART_Receive_IT(&huart1, (uint8_t*)&Uart_Buffer[Uart_Index], 1);
    }
}

/*
 * 处理普通按键命令。
 * STOP不在这里等待解析，而是由串口中断直接置g_stop_request标志。
 */
void ANJIAN_command(void) {
    if (collect_flag) {
        /* one / three 只控制下方时域波形，不修改任何数值函数。 */
        if (strcmp(Uart_Command, "one") == 0) {
            Wave_Reconstruct_SetCycles(1U);

            /* 已有有效 FFT 结果时立即显示一个完整周期。 */
            if (g_fft_result.valid != 0U) {
                Wave_Reconstruct_Show(&g_fft_result);
            }
        }
        else if(strcmp(Uart_Command, "three") == 0){
            Wave_Reconstruct_SetCycles(3U);

            /* 已有有效 FFT 结果时立即显示三个完整周期。 */
            if (g_fft_result.valid != 0U) {
                Wave_Reconstruct_Show(&g_fft_result);
            }
        }

        memset(Uart_Command, 0, sizeof(Uart_Command));
        collect_flag = 0;
    }
}

/*
 * 真正执行STOP。放在主循环中，不在串口中断里调用HAL停止函数。
 */
void Process_Stop_Request(void)
{
    if (g_stop_request != 0)
    {
        g_adc_run_enabled = 0;
        HAL_TIM_Base_Stop(&htim3);
        HAL_ADC_Stop_DMA(&hadc1);
        adcDataReady = 0;
        g_stop_request = 0;
    }
}

/* USER CODE END PV */

/* Private function prototypes -----------------------------------------------*/
void SystemClock_Config(void);
/* USER CODE BEGIN PFP */

/* USER CODE END PFP */

/* Private user code ---------------------------------------------------------*/
/* USER CODE BEGIN 0 */

/* USER CODE END 0 */

/**
  * @brief  The application entry point.
  * @retval int
  */
int main(void)
{

  /* USER CODE BEGIN 1 */

  /* USER CODE END 1 */

  /* MCU Configuration--------------------------------------------------------*/

  /* Reset of all peripherals, Initializes the Flash interface and the Systick. */
  HAL_Init();

  /* USER CODE BEGIN Init */

  /* USER CODE END Init */

  /* Configure the system clock */
  SystemClock_Config();

  /* USER CODE BEGIN SysInit */

  /* USER CODE END SysInit */

  /* Initialize all configured peripherals */
  MX_GPIO_Init();
  MX_DMA_Init();
  MX_ADC1_Init();
  MX_TIM3_Init();
  MX_USART1_UART_Init();
  /* USER CODE BEGIN 2 */

  /* USER CODE END 2 */

  /* Infinite loop */
  /* USER CODE BEGIN WHILE */
  FFT_Analysis_Init();
  FFT_Display_Init();
  Wave_Reconstruct_Init();
  DIF_Init();
//  Generate_Sine_Wave2(1,1);
  
  HAL_UART_Receive_IT(&huart1, (uint8_t*)&Uart_Buffer[0], 1);
  
  HAL_ADC_Start_DMA(&hadc1, (uint32_t*)adcBuffer, FFT_ANALYSIS_POINT_COUNT);
  HAL_TIM_Base_Start(&htim3); 
  while (1)
  {
	  ANJIAN_command();
      Process_Stop_Request();
	  if (adcDataReady == 1)
        {

            /*
             * =============== 第三问：纯数字双采样率干扰抑制 ===============
             *
             * 第1帧仍使用原工程已经稳定的 Fs1=1.4MSPS。
             * 先保存主帧，再临时用 Fs2 采第二帧。
             */
            if ((g_adc_run_enabled != 0U) &&
                (g_stop_request == 0U) &&
                (g_dif_sample_stage == 0U))
            {
                if (DIF_StorePrimaryFrame(adcBuffer,
                                          FFT_ANALYSIS_POINT_COUNT) != 0U)
                {
                    adcDataReady = 0U;
                    g_dif_sample_stage = 1U;

                    /*
                     * Fs2 = 84MHz/(68+1)
                     *     = 1.217391304MSPS
                     * Nyquist≈608.7kHz，仍覆盖题目500kHz。
                     */
                    ThirdQuestion_SetSampleARR(DIF_SECONDARY_TIM3_ARR);

                    HAL_ADC_Start_DMA(&hadc1,
                                      (uint32_t*)adcBuffer,
                                      FFT_ANALYSIS_POINT_COUNT);
                    HAL_TIM_Base_Start(&htim3);

                    /*
                     * 等第二帧，不进入下面任何旧FFT/显示代码。
                     * 因此旧数值显示函数无需修改。
                     */
                    continue;
                }
            }

            /*
             * 第2帧完成：
             * 识别“换采样率后发生移动”的高频干扰混叠峰，
             * 在保存的 Fs1 主帧中联合拟合并只减掉干扰正弦。
             */
            if ((g_adc_run_enabled != 0U) &&
                (g_stop_request == 0U) &&
                (g_dif_sample_stage == 1U))
            {
                const uint16_t *filtered_primary;

                (void)DIF_ProcessSecondaryFrame(adcBuffer,
                                                FFT_ANALYSIS_POINT_COUNT,
                                                &g_dif_result);

                /* 下一轮立即恢复原工程的1.4MSPS。 */
                ThirdQuestion_SetSampleARR(DIF_PRIMARY_TIM3_ARR);
                g_dif_sample_stage = 0U;

                /*
                 * 得到的始终是 Fs1 主帧：
                 * 1) 有干扰 -> 已数字抵消；
                 * 2) 无干扰 -> 原样；
                 * 3) 极端碰撞/识别失败 -> 保留原主帧，旧界面不会卡死。
                 *
                 * 复制回原 adcBuffer 后，下面原有代码完全照旧工作：
                 * FFT -> 幅值校准 -> Urms/Upp -> 频谱 -> one/three -> LCD。
                 */
                filtered_primary = DIF_GetFilteredPrimaryFrame();

                if (filtered_primary != 0)
                {
                    memcpy(adcBuffer,
                           filtered_primary,
                           sizeof(adcBuffer));
                }
            }

            /* FFT只读取ADC数据，不修改LCD显示协议。 */
            if ((g_adc_run_enabled != 0) && (g_stop_request == 0))
            {
                if (FFT_Analysis_Process(adcBuffer, FFT_ANALYSIS_POINT_COUNT) != 0U)
                {
                    FFT_Display_ShowResult(&g_fft_result);

                    /* 按过 one/three 后，用同一帧 FFT 结果更新所选周期波形。 */
                    if ((Wave_Reconstruct_IsEnabled() != 0U) &&
                        (g_stop_request == 0U))
                    {
                        Wave_Reconstruct_Show(&g_fft_result);
                    }
                }
            }

            /*
             * 未按 one/three 时，保持原来的 ADC 原始波形显示。
             * 按过 one/three 后，禁止原始波形紧接着覆盖重构波形。
             * Send_Wave_Buffer() 函数本身完全没有修改。
             */
            if (Wave_Reconstruct_IsEnabled() == 0U)
            {
                Send_Wave_Buffer();
            }
            else
            {
                /* 原函数平时负责清 adcDataReady；跳过时在这里清标志。 */
                adcDataReady = 0;
            }

            /* STOP后不能在这里重新启动ADC。 */
            if ((g_adc_run_enabled != 0) && (g_stop_request == 0))
            {
                HAL_ADC_Start_DMA(&hadc1, (uint32_t*)adcBuffer, FFT_ANALYSIS_POINT_COUNT);
                HAL_TIM_Base_Start(&htim3);
            }
		}
	
    /* USER CODE END WHILE */

    /* USER CODE BEGIN 3 */
  }
  /* USER CODE END 3 */
}

/**
  * @brief System Clock Configuration
  * @retval None
  */
void SystemClock_Config(void)
{
  RCC_OscInitTypeDef RCC_OscInitStruct = {0};
  RCC_ClkInitTypeDef RCC_ClkInitStruct = {0};

  /** Configure the main internal regulator output voltage
  */
  __HAL_RCC_PWR_CLK_ENABLE();
  __HAL_PWR_VOLTAGESCALING_CONFIG(PWR_REGULATOR_VOLTAGE_SCALE1);

  /** Initializes the RCC Oscillators according to the specified parameters
  * in the RCC_OscInitTypeDef structure.
  */
  RCC_OscInitStruct.OscillatorType = RCC_OSCILLATORTYPE_HSI;
  RCC_OscInitStruct.HSIState = RCC_HSI_ON;
  RCC_OscInitStruct.HSICalibrationValue = RCC_HSICALIBRATION_DEFAULT;
  RCC_OscInitStruct.PLL.PLLState = RCC_PLL_ON;
  RCC_OscInitStruct.PLL.PLLSource = RCC_PLLSOURCE_HSI;
  RCC_OscInitStruct.PLL.PLLM = 8;
  RCC_OscInitStruct.PLL.PLLN = 168;
  RCC_OscInitStruct.PLL.PLLP = RCC_PLLP_DIV2;
  RCC_OscInitStruct.PLL.PLLQ = 4;
  if (HAL_RCC_OscConfig(&RCC_OscInitStruct) != HAL_OK)
  {
    Error_Handler();
  }

  /** Initializes the CPU, AHB and APB buses clocks
  */
  RCC_ClkInitStruct.ClockType = RCC_CLOCKTYPE_HCLK|RCC_CLOCKTYPE_SYSCLK
                              |RCC_CLOCKTYPE_PCLK1|RCC_CLOCKTYPE_PCLK2;
  RCC_ClkInitStruct.SYSCLKSource = RCC_SYSCLKSOURCE_PLLCLK;
  RCC_ClkInitStruct.AHBCLKDivider = RCC_SYSCLK_DIV1;
  RCC_ClkInitStruct.APB1CLKDivider = RCC_HCLK_DIV4;
  RCC_ClkInitStruct.APB2CLKDivider = RCC_HCLK_DIV2;

  if (HAL_RCC_ClockConfig(&RCC_ClkInitStruct, FLASH_LATENCY_5) != HAL_OK)
  {
    Error_Handler();
  }
}

/* USER CODE BEGIN 4 */

/* USER CODE END 4 */

/**
  * @brief  This function is executed in case of error occurrence.
  * @retval None
  */
void Error_Handler(void)
{
  /* USER CODE BEGIN Error_Handler_Debug */
  /* User can add his own implementation to report the HAL error return state */
  __disable_irq();
  while (1)
  {
  }
  /* USER CODE END Error_Handler_Debug */
}
#ifdef USE_FULL_ASSERT
/**
  * @brief  Reports the name of the source file and the source line number
  *         where the assert_param error has occurred.
  * @param  file: pointer to the source file name
  * @param  line: assert_param error line source number
  * @retval None
  */
void assert_failed(uint8_t *file, uint32_t line)
{
  /* USER CODE BEGIN 6 */
  /* User can add his own implementation to report the file name and line number,
     ex: printf("Wrong parameters value: file %s on line %d\r\n", file, line) */
  /* USER CODE END 6 */
}
#endif /* USE_FULL_ASSERT */
