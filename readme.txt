/*************************************************************************/
/*			捷联惯性导航仿真程序	                         */
/*			作者：西北工业大学 --- 严恭敏                     */
/*			E-mail: yangongmin@163.com                       */
/*			时间：2012-02-03                                 */
/*************************************************************************/

导航坐标系：东-北-天
载体坐标系：右-前-上
姿态角范围：-PI/2<=pitch<=PI/2, -PI<roll<=PI, -PI<yaw<=PI
	    注意程序中方位北偏西为正
详细资料参考作者论文：《捷联惯导算法及车载组合导航系统研究》
	    或《车载自主定位定向系统研究》
	    或《捷联惯导系统动基座初始对准及其它相关问题研究》
	    或《惯性仪器测试与数据分析》讲义
	
常用(习惯)变量符号说明：
	Ts:   采样步长(周期)
	att:  姿态角向量[俯仰角;横滚角;方位角]; qnb: 姿态四元数: Cnb: 姿态矩阵
	vn:   速度[东向;北向;天向]
	pos:  地理位置[纬度;经度;高度]
	eb:   陀螺常值漂移; web: 陀螺角度随机游走系数
	db:   加计常值零偏; wdb: 加计速度随机游走系数
	wbib: 陀螺采样角速度; fbsf: 加计采样比力
	wm:   陀螺采样角增量; vm: 加计采样速度增量
	wnie: 地球自转在导航系投影; wnen: 速度引起导航系旋转; gn: 重力矢量
	phi:  姿态误差角; dvn: 速度误差; dpos: 位置误差

全局变量：
	glvs 全局变量赋初值

子程序包括：
	a2caw   欧拉角微分方程系数矩阵，a2cwa是其逆阵
	askew   由向量求反对称阵
	a2cnb   姿态角转化为姿态矩阵
	a2qnb   姿态角转化为姿态四元数
	rv2q    旋转矢量转化为变换四元数
	qconj   四元数求共轭
	qmul    两四元数相乘
	qmulv   向量通过变换四元数进行坐标变换
	q2cnb   姿态四元数转化为姿态矩阵 
	q2att   姿态四元数转化为姿态角
	qaddphi 真实姿态四元数加平台误差角得计算四元数（phi一般为小失准角）
	qdelphi 由计算四元数减平台误差角得真实姿态四元数
	qq2phi  从真实姿态四元数和计算四元数中提取平台误差角
	qaddafa 真实姿态四元数加欧拉平台误差角得计算四元数（afa可以是大失准角）
	qdelafa 由计算四元数减欧拉平台误差角得真实姿态四元数
	qq2afa  从真实姿态四元数和计算四元数中提取欧拉平台误差角
	q2rv    变换四元数转化为旋转矢量
	m2att   姿态矩阵转化为姿态角
	m2qnb   姿态矩阵转化为姿态四元数
	dv2atti 双矢量定姿(例如求静态粗对准矩阵)
	align_i0  基于惯性参考系的抗晃动粗对准
	compasskxyz 计算罗经对准控制率参数
	compassCmd 罗经对准指令角速率控制率
	earth   计算有关地球参数的函数
	cnscl   圆锥和划船误差补偿
	trj     简单轨迹生成算法
	drift_bias 设置陀螺和加速度计误差参数
	ImuAddErr 对Imu传感器增量加入仿真误差
	ImuStatic 获得静态下Imu传感器测量信息
	nav_init 导航参数初始化
	nav_err 计算导航误差
	sins    捷联惯导算法
	DR	航位推算算法
	getf    求卡尔曼滤波系统矩阵Ft
	kalman  离散卡尔曼滤波
	kfdis   连续卡尔曼滤波状态方程离散化
	RLS	递推最小二乘法
	ekf	扩展Kalman滤波
	large_phi_model 大姿态误差角非线性状态模型
	ukf     UKF滤波(测量线性、噪声加性)
	markov  仿真马尔可夫过程
	timedisp 程序运行时间进度显示
	make_dll 将m文件编译成dll文件，可加快运行速度

tools下子程序包括
	allan   阿仑方差分析
	meann   相继n个数求平均
	incre   计算累计增量
	r2d,r2dm,r2dms 从弧度到度/度分/度分秒转换
	d2r,dm2r,dms2r 从度/度分/度分秒到弧度转换
	rfu     将惯性器件输出(如果不是“右-前-上”的话)转化至“右-前-上”方向

使用步骤:
	(1)设置路径，在Matlab主界面选择: File -> SetPath... -> Add with
	   Subfolders... -> 选择本文件所在目录 -> 确定 -> Save -> Close
	(2)运行test_trj生成轨迹
	(3)运行test_sins进行捷联惯导解算仿真
	(4)运行test_SINS_err_verify验证惯导误差方程推导的准确性
	(5)运行test_SINS_GPS进行SINS/GPS组合仿真
	(6)运行test_SINS_DR进行SINS/DR组合仿真。

其它演示程序包括：
	test_cone_error 圆锥误差仿真
	test_scull_error 划船误差仿真
	test_drift_random_walk 随机游走仿真
	test_align_kalman_fn kalman滤波初始对准仿真
	test_align_compass_static 静基座罗经法初始对准仿真
	test_align_compass_moving 动基座罗经法初始对准仿真
	test_align_compass_reverse 基于逆向算法的罗经法初始对准仿真
	test_align_ekf_5, test_align_ekf_10 大方位误差角EKF滤波初始对准仿真
	test_align_ukf 大姿态误差角UKF滤波初始对准仿真
	test_sins_static 静态捷联惯导解算仿真
	test_sins_static_long_time 长时间惯导误差规律
	test_SINS_GPS_static 静态SINS/GPS组合卡尔曼滤波演示
	test_sins_ccd 静态惯导/星敏感器组合(理想化)
    传递对准：
	test_transfer_trj 生成摇翼机动轨迹
	test_transfer_imu_sim 产生传递对准子惯导输出
	test_transfer_align 速度+姿态匹配传递对准仿真

实测数据简要说明：
	lgimu.dat 惯性级激光惯组放置车上，有人员上下车干扰，采集约半小时，采样周期8ms；
	   共6列数据:前3为角增量(当量0.932角秒/脉冲)，后3为速度增量(当量500ug*s/脉冲,
	   1ug*s=9.7803267714*1e-6m/s)；采集地点(西工大自动化学院惯性技术实验室)位置：
	   纬度34.246048度; 经度108.909663度; 高度380米。作者只作了罗经对准分析，读者
	   还可对该数据进行其它对准方法，及惯性导航等处理。
	test_align_compass_lgimu 实测激光SIMU数据罗经对准
	test_align_para_reco_lgimu 参数辨识初始精对准
	test_align_kalman_vn_lgimu 以速度作为观测量的Kalman初始对准
