clear all
glvs;
imu = load('data\lgimu.dat');  % 约半小时数据，采样周期8ms，共6列数据:前3为角增量，后3为速度增量
imu = [imu(:,1:3)*0.932*glv.sec, imu(:,4:6)*500*glv.ug];
Ts = 0.008;   % 步长
[kxy, kz] = compasskxyz(20, 200);
vn = [0;0]; dpos = [0;0];  wnc = zeros(3,1); % 状态初始值
pos = [34.246048*glv.deg; 108.909663*glv.deg; 380];  % 西工大自动化学院惯性技术实验室位置
[wnie, wnen, gn] = earth(pos);
% qnb = a2qnb([0.8; 0.3; -90.6]*glv.deg); % 姿态大致值
[att, pi0k, pib0k] = align_i0(imu(1:30*125,1:3), imu(1:30*125,4:6), pos, Ts);
qnb = a2qnb(att(end,:)');
q2att(qnb)/glv.deg
t = 600;  % 总时间长度
len = fix(t/Ts); attk=zeros(len,3);
for k=1:len
    wbib = imu(k,1:3)'/Ts;
    fbsf = imu(k,4:6)'/Ts;
    qnb = qmul( qnb, rv2q((wbib-qmulv(qconj(qnb),wnie+wnc))*Ts) );  % 带反馈控制项wnc的姿态更新
    fn = qmulv(qnb, fbsf);  % 比力变换
    attk(k,:) = q2att(qnb)';
    [vn, dpos, wnc] = compassCmd(fn, vn, [0;0], kxy, Ts, dpos, wnc, kz, wnie(2), k<(50/Ts)); 
    timedisp(k, Ts, 100);
end
time = [1:length(attk)]*Ts;
figure
subplot(3,1,1), plot(time,attk(:,1)/glv.deg), ylabel('\it\theta\rm / \circ'); grid on
subplot(3,1,2), plot(time,attk(:,2)/glv.deg), ylabel('\it\gamma\rm / \circ'); grid on
subplot(3,1,3), plot(time,attk(:,3)/glv.deg), ylabel('\it\psi\rm / \circ'); grid on
xlabel('\itt \rm / s'); 

    