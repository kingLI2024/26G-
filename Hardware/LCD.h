#ifndef _lcd_H_
#define _lcd_H_



void HMI_send_string(char* name, char* showdata);
void HMI_send_number(char* name, int num);
void HMI_send_float(char* name, float num);


void HMI_send_wave(int id, int channel, int value);
//void HMI_send_wave(char* name, int channel, int value);
void HMI_clear_wave(int id, int channel);
//void HMI_clear_wave(char* name, int channel);



void Generate_Sine_Wave(void);//
void Generate_Sine_Wave2(int CYCLES,float value);

void Send_Wave_Point(void);
void Send_Wave_Point_With_Display(void);//采集发送一个波形点显示数值
void Start_Wave_Collection(void);//采500个点
void Start_Wave_Collection_Loop(void);//连续采集
#define SCREEN_WIDTH 200// 改成你实际的曲线控件宽度
#define S0_ID 9// ID
//#define CYCLES 3          // 显示3个完整周期
	
#endif 
