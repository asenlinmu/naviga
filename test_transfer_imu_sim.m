clear all
glvs
load data\trj_transfer
sigma = [6;-10;7]*glv.min; tau = [.5;.4;10];  % 挠曲变形二阶马尔可夫过程
len = length(trj_k);
[thetak,beta,Q,omegak] = markov(sigma, tau, Ts, len, 2);
time = [1:length(thetak)]'*Ts;
figure
subplot(211),plot(time, thetak/glv.min), grid on, ylabel('\it\theta\rm / \prime');
subplot(212),plot(time, omegak/glv.deg), grid on, ylabel('\it\omega\rm / \circ/s');
xlabel('\itt\rm / s');

mub = [.3; .4; -.2]*glv.deg; %安装误差角
qbba = rv2q(mub); qbabs = rv2q(thetak(1,:)'); qbbs = qmul(qbba,qbabs);  
qnbs0 = qmul(a2qnb(trj_0(1,1:4)'),qbbs); %子惯导真实姿态初值
wb = zeros(len,3); fb = wb; qnbsk = zeros(len,4);
for k=1:len
    qbabs = rv2q(thetak(k,:)');
    qbbs = qmul(qbba,qbabs);
    qnbsk(k,:) = qmul(a2qnb(trj_k(k,1:4)'),qbbs)'; %子惯导真实姿态
    wb(k,:) = qmulv(qconj(qbbs),trj_k(k,10:12)')'+omegak(k,:);
    fb(k,:) = qmulv(qconj(qbbs),trj_k(k,13:15)')';
end
[eb,web,db,wdb] = drift_bias([100,200,300; 10,20,30; 3,4,5; 5,4,3]);
[wm,vm] = ImuAddErr(wb*Ts,fb*Ts,eb,web,db,wdb,Ts);
save data\imu_transfer wm vm eb web db wdb Ts Q beta thetak omegak mub qnbs0 qnbsk
figure
subplot(3,2,1),plot(time,wm(:,1)/glv.deg), ylabel('\it\Delta\theta_x\rm / \circ'); grid on
subplot(3,2,3),plot(time,wm(:,2)/glv.deg), ylabel('\it\Delta\theta_y\rm / \circ'); grid on
subplot(3,2,5),plot(time,wm(:,3)/glv.deg), ylabel('\it\Delta\theta_z\rm / \circ'); grid on
xlabel('\itt\rm / s');
subplot(3,2,2),plot(time,vm(:,1)), ylabel('\it\DeltaV_x\rm / m/s'); grid on
subplot(3,2,4),plot(time,vm(:,2)), ylabel('\it\DeltaV_y\rm / m/s'); grid on
subplot(3,2,6),plot(time,vm(:,3)), ylabel('\it\DeltaV_z\rm / m/s'); grid on
xlabel('\itt\rm / s');
