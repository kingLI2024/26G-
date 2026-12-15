#include "lcd.h"	
#include <stdio.h>
#include "main.h"
#include "usart.h"
#include "adc.h"
#include <string.h>
#include "math.h"

/* STOP request flag, defined in main.c. */
extern volatile uint8_t g_stop_request;

//  例子
//  HMI_send_string("t0.txt", "sign1");
//  HMI_send_number("x0.val", 123);
//char Uart_Buffer[20];
//uint8_t Uart_Index = 0;
//  HAL_UART_Receive_IT(&huart1, (uint8_t *)Uart_Buffer, 1);//接收中断
  
  
// 接收完成回调函数
//void HAL_UART_RxCpltCallback(UART_HandleTypeDef *huart)
//{
//    if (huart->Instance == USART1)
//    {
//        uint8_t c = Uart_Buffer[0];  // 读取接收到的字节
//        
//        if (c == 0xFF)
//        {
//			HMI_send_string("t0.txt", "successful");
//           
//            // 建议用之前的方法，或者用环形缓冲区
//            // 简单起见，这里用全局数组存指令（仅作示例）
//        }
//        
//        // 继续接收下一个字节
//        HAL_UART_Receive_IT(&huart1, (uint8_t *)Uart_Buffer, 1);
//    }
//}
int test_num = 0;
float test_float = 0;

void HMI_send_string(char* name, char* showdata)
{
    // printf("t0.txt=\"%d\"\xff\xff\xff", num);
   // printf("%s=\"%s\"\xff\xff\xff", name, showdata);
	char buffer[50];
    sprintf(buffer, "%s=\"%s\"\xff\xff\xff", name, showdata);
    HAL_UART_Transmit(&huart1, (uint8_t*)buffer, strlen(buffer), 100);
	
}
void HMI_send_number(char* name, int num)
{
    // printf("t0.txt=\"%d\"\xff\xff\xff", num);
    //printf("%s=%d\xff\xff\xff", name, num);
	char buffer[30];
    sprintf(buffer, "%s=%d\xff\xff\xff", name, num);
    HAL_UART_Transmit(&huart1, (uint8_t*)buffer, strlen(buffer), 100);
}
void HMI_send_float(char* name, float num)
{
    // printf("t0.txt=\"%d\"\xff\xff\xff", num);
    //printf("%s=%d\xff\xff\xff", name, (int)(num * 100));
	char buffer[30];
    sprintf(buffer, "%s=%d\xff\xff\xff", name, (int)(num));
    HAL_UART_Transmit(&huart1, (uint8_t*)buffer, strlen(buffer), 100);
}


// ===== 4. 发送波形数据点 =====
// 用法：HMI_send_wave(4, 0, 128)
// 发送：add s0,0,128\xff\xff\xff
void HMI_send_wave(int id, int channel, int value)
{
    char buffer[64];
	
    sprintf(buffer, "add %d,%d,%d\xff\xff\xff", id, channel, value);
    HAL_UART_Transmit(&huart1, (uint8_t*)buffer, strlen(buffer), 100);
}

// ===== 5. 清空波形 =====
// 用法：HMI_clear_wave(4, 0)
// 发送：cle s0,0\xff\xff\xff
void HMI_clear_wave(int id, int channel)
{
    char buffer[30];
    sprintf(buffer, "cle %d,%d\xff\xff\xff", id, channel);
    HAL_UART_Transmit(&huart1, (uint8_t*)buffer, strlen(buffer), 100);
}


// 如果是软件模拟正弦波
void Generate_Sine_Wave(void)
{
    uint8_t wave_value = 0;
    
//    HMI_clear_wave(4, 0);
    
    for (int i = 0; i < 200; i++)
    {
        // 生成0~255的正弦波
        wave_value = (uint8_t)(100 + 100 * sin(0.0377 * i));
		HMI_send_float("x0.val", wave_value); 
        HMI_send_wave(9, 0, wave_value);
        HAL_Delay(20);
    }
     
}

void Generate_Sine_Wave2(int CYCLES,float value)
{
    uint8_t wave_value = 0;
    
//    HMI_clear_wave(S0_ID, 0);
    
    for (int i = 0; (i < SCREEN_WIDTH*50) && (g_stop_request == 0); i++)
{
    float angle = 2 * 3.14159f * CYCLES * i / SCREEN_WIDTH;
    wave_value = (uint8_t)(75 + 75* value * sin(angle));
    
//    HMI_send_float("x0.val", wave_value); 
    HMI_send_wave(S0_ID, 0, wave_value);
    HAL_Delay(1);
}
     
}



// ===== 采集并发送一个波形点 =====
void Send_Wave_Point(void)
{
    uint16_t adc_value = 0;
    
    // 1. 启动ADC采集
    HAL_ADC_Start(&hadc1);
    if (HAL_ADC_PollForConversion(&hadc1, 100) == HAL_OK)
    {
        adc_value = HAL_ADC_GetValue(&hadc1);
    }
    HAL_ADC_Stop(&hadc1);
    
    // 2. ADC值(0~4095)映射到波形(0~255)
    uint8_t wave_value = (uint8_t)(adc_value * 255 / 4095);
    
    // 3. 发送波形点
    HMI_send_wave(1, 0, wave_value);
}

// ===== 采集并发送一个波形点（带数值显示） =====
void Send_Wave_Point_With_Display(void)
{
    uint16_t adc_value = 0;
    float voltage = 0;
    uint8_t wave_value = 0;
    
    // 1. 启动ADC采集
    HAL_ADC_Start(&hadc1);
    if (HAL_ADC_PollForConversion(&hadc1, 100) == HAL_OK)
    {
        adc_value = HAL_ADC_GetValue(&hadc1);
    }
    HAL_ADC_Stop(&hadc1);
    
    // 2. 计算实际电压（假设参考电压3.3V）
    voltage = adc_value * 3.3f / 4095;
    
    // 3. ADC值(0~4095)映射到波形(0~255)
    wave_value = (uint8_t)(adc_value * 255 / 4095);
    
    // 4. 发送到串口屏
    HMI_send_wave(4, 0, wave_value);      // 画波形
    HMI_send_float("x0.val", voltage);       // 显示电压值
}


// ===== 连续采集发送（主程序调用） =====
void Start_Wave_Collection(void)
{
    HMI_clear_wave(1, 0);                 // 清空旧波形
    
    for (int i = 0; i < 500; i++)            // 采集500个点
    {
        Send_Wave_Point_With_Display();
        HAL_Delay(10);                       // 10ms采集一个点
    }
    
}

// ===== 连续采集（无限循环） =====
void Start_Wave_Collection_Loop(void)
{
    HMI_clear_wave(4, 0);
    
    while(1)
    {
        Send_Wave_Point_With_Display();
        HAL_Delay(10);
    }
}



