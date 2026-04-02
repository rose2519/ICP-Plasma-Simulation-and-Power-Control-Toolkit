
#include "udf.h"
#include <math.h>
#include <stdio.h>

DEFINE_ADJUST(my_adjust, d)//求磁场电场分布
{

	real PI = 3.14159;
	real f = 1.7e6;//电流频率
	real OMIGA = 10.68e6;//角频率

	Thread* t;
	cell_t c;
	thread_loop_c(t, d)
	{
		begin_c_loop(c, t)
		{
			real xc[ND_ND];
			C_CENTROID(xc, c, t);
			real temp = C_T(c, t);

			real a = 5.368e-13;
			real b = 3.935;
			real x = xc[0];
			real r = xc[1];
			//下边的UDM0是电导率

			if (xc[1] < 0.0375)
			{
				if (temp <= 5000)
				{
					C_UDMI(c, t, 0) = 125;
				}

				else if (temp <= 10500)
				{
					C_UDMI(c, t, 0) = a * pow(temp, b);
				}
				else
					C_UDMI(c, t, 0) = 3286;
			}
			else
			{
				C_UDMI(c, t, 0) = 0.1;
			}

			/***********************************************/
			C_UDMI(c, t, 1) = C_UDSI_G(c, t, 0)[0]; //磁矢势实部a的x方向分量梯度
			C_UDMI(c, t, 2) = C_UDSI_G(c, t, 0)[1]; //磁矢势实部a的y方向分量梯度
			C_UDMI(c, t, 3) = C_UDSI_G(c, t, 1)[0]; //磁矢势虚部b的x方向分量梯度
			C_UDMI(c, t, 4) = C_UDSI_G(c, t, 1)[1]; //磁矢势虚部b的y方向分量梯度
			/***********************************************/

			C_UDMI(c, t, 6) = C_UDSI(c, t, 0) * C_UDSI(c, t, 0) + C_UDSI(c, t, 1) * C_UDSI(c, t, 1);//a²+b²

			//焦耳热热流密度
			C_UDMI(c, t, 7) = 0.5 * C_UDMI(c, t, 0) * OMIGA * OMIGA * C_UDMI(c, t, 6);//

			//洛伦兹力
			C_UDMI(c, t, 8) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[1] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[1]);//Fr
			C_UDMI(c, t, 9) = -0.5 * OMIGA * C_UDMI(c, t, 0) * (C_UDSI(c, t, 0) * C_UDSI_G(c, t, 1)[0] - C_UDSI(c, t, 1) * C_UDSI_G(c, t, 0)[0]);//Fz

			//源项中的一部分
			C_UDMI(c, t, 10) = C_UDSI(c, t, 0) / (xc[1]*xc[1]);//   a/r2
			C_UDMI(c, t, 11) = C_UDSI(c, t, 1) / (xc[1]*xc[1]);//   b/r2

			//电场强度
			C_UDMI(c, t, 12) = OMIGA * C_UDSI(c, t, 1);  // Er，电场实部
			C_UDMI(c, t, 13) = -OMIGA * C_UDSI(c, t, 0); // Ei，电场虚部

			//等离子体电流密度
			C_UDMI(c, t, 14) = C_UDMI(c, t, 0) * C_UDMI(c, t, 12);// 电流密度实部Jr 
			C_UDMI(c, t, 15) = C_UDMI(c, t, 0) * C_UDMI(c, t, 13);// 电流密度虚部Ji

			//轴向磁感应强度Bz
			C_UDMI(c, t, 16) = C_UDSI(c, t, 0) / xc[1] + C_UDSI_G(c, t, 0)[1];//实部
			C_UDMI(c, t, 17) = C_UDSI(c, t, 1) / xc[1] + C_UDSI_G(c, t, 1)[1];//虚部
			//径向磁感应强度Br
			C_UDMI(c, t, 18) = -C_UDSI_G(c, t, 0)[0];//实部
			C_UDMI(c, t, 19) = -C_UDSI_G(c, t, 1)[0];//虚部
			/***********************************************/


		}
		end_c_loop(c, t)
	}
}

/***********************************************/

//uds0就是实部方程，uds1就是虚部方程
//实部有无在稳态中没影响

DEFINE_SOURCE(source_uds0_coil, c, t, dS, eqn)//线圈附近源项uds0
{
	real source ;
	real PI = 3.1415926;
	real OMIGA = 10.68e6;//角频率
	real miu = 1.2567e-6;//真空磁导率
	real R = 0.004;//线圈半径，单位m
	real Ic =350;//线圈初始电流，单位A
	real Jc = Ic/(PI*R*R);//线圈的输入电流电流密度
	real xc[ND_ND];
	C_CENTROID(xc, c, t);

	source = miu * Jc - C_UDMI(c, t, 10);
	dS[eqn] = 0.0;
	return source;
}

/***********************************************/
DEFINE_SOURCE(source_uds1_coil, c, t, dS, eqn)//线圈附近源项uds1
{
	real source;
	source = -C_UDMI(c, t, 11);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds0_plasma, c, t, dS, eqn)//等离子体区域源项uds0
{
	real source;
	real miu = 1.2567e-6;//真空磁导率
	real OMIGA = 10.68e6;//角频率
	real xc[ND_ND];
	C_CENTROID(xc, c, t);
	real r = xc[1];
	real u = C_U(c, t);
	real v = C_V(c, t);
	if (r < 1e-10) r = 1e-10;
	source = miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 1) - C_UDMI(c, t, 10) - miu * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 1) + v * C_UDMI(c, t, 2) + v * C_UDSI(c, t, 0) / r);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds1_plasma, c, t, dS, eqn)//等离子体区域源项uds1
{
	real source;
	real miu = 1.2567e-6;//真空磁导率
	real OMIGA =10.68e6;//角频率
	real xc[ND_ND];
	C_CENTROID(xc, c, t);
	real r = xc[1];
	real u = C_U(c, t);
	real v = C_V(c, t);
	if (r < 1e-10) r = 1e-10;
	source = -miu * C_UDMI(c, t, 0) * OMIGA * C_UDSI(c, t, 0) - C_UDMI(c, t, 11) - miu * C_UDMI(c, t, 0) * (u * C_UDMI(c, t, 3) + v * C_UDMI(c, t, 4) + v * C_UDSI(c, t, 1) / r);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds0_air, c, t, dS, eqn)//空气区域源项uds0
{
	real source;
	source = -C_UDMI(c, t, 10);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/
DEFINE_SOURCE(source_uds1_air, c, t, dS, eqn)//空气区域源项uds1
{
	real source;
	source = -C_UDMI(c, t, 11);
	dS[eqn] = 0.0;
	return source;
}
/***********************************************/

DEFINE_SOURCE(z_potential_Vector, c, t, dS, eqn)//轴向动量源项,括号里头的第一个是名字，要用英文
{
	real source;
	source = C_UDMI(c, t, 9);
	dS[eqn] = 0.0;
	return source;
}
/************************************************/
DEFINE_SOURCE(r_potential_Vector, c, t, dS, eqn)//径向动量源项
{
	real source;
	source = C_UDMI(c, t, 8);
	dS[eqn] = 0.0;
	return source;
}
/************************************************/
DEFINE_SOURCE(energy_Joule, c, t, dS, eqn)//能量源项设置
{
	real source;
	real T = C_T(c, t);
	real xc[ND_ND];
	C_CENTROID(xc, c, t);
	source = C_UDMI(c, t, 7);
	dS[eqn] = 0.0;
	return source;
}








