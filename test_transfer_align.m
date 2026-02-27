clear all
glvs
load data\trj_transfer
load data\imu_transfer
qnbs = a2qnb(trj_0(1,1:3)'); vns = trj_0(1,4:6)';  %初始值设置
o3 = zeros(3,3); I3 = eye(3);
Phikk_1 = eye(21); Phikk_1(16:18,19:21) = I3*Ts; Phikk_1(19:21,16:21) = [-diag(beta)^2*Ts, -2*diag(beta)*Ts+I3];
Hk = [eye(6), zeros(6,15)]; 
Qk = diag([[0.01;0.01;0.01]*glv.dph; [10;10;10]*glv.ug; zeros(12,1); sqrt(Q)])^2*Ts;
Rk = diag([[1;1;1]*glv.min; [.1;.1;.1]])^2;
Pk = diag([[10;10;10]*glv.deg; [10;10;10]; [10;10;10]*glv.dph; [1;1;1]*glv.mg; ...
        [10;10;10]*glv.deg; [1;1;1]*glv.deg; [10;10;10]*glv.dps])^2;
Xk = zeros(21,1); 
len = length(wm); 
inserr=zeros(len,6); Xkk = zeros(len,21); Zkk = zeros(len,6);
for k=1:len
    qnbm = a2qnb(trj_k(k,1:3)'); vnm=trj_k(k,4:6)'; posm=trj_k(k,7:9)';  %主惯导
    [wnie, wnen, gn, retp] = earth(posm, vnm);   wnin = wnie+wnen;
    dvn = qmulv(qnbs,vm(k,:)'); vns = vns + dvn + (gn-cross(wnie+wnin,vnm))*Ts; %子惯导解算
    qnbs = qmul(qnbs, rv2q(wm(k,:)'-qmulv(qconj(qnbs),wnin*Ts)));
    Cnbs = q2cnb(qnbs);
    Phikk_1(1:6,1:3) = [-askew(wnin)*Ts+I3; askew(dvn)]; %一步转移矩阵
    Phikk_1(1:3,7:9) = -Cnbs*Ts; Phikk_1(4:6,10:12) = Cnbs*Ts;
    Hk(1:3,13:18) = [-Cnbs,-Cnbs];  %量测矩阵
    Zk = [qq2phi(qnbs,qnbm); vns-vnm]; %量测
    [Xk, Pk, Kk] = kalman(Phikk_1, Qk, Xk, Pk, Hk, Rk, Zk);
    inserr(k,:) = [qq2phi(qnbs,qnbsk(k,:)')', (vns-vnm)']; Xkk(k,:) = Xk'; Zkk(k,:) = Zk';
end
time = [1:length(inserr)]*Ts;
figure,
subplot(221),plot(time,Xkk(:,1:3)/glv.min), hold on, plot(time,inserr(:,1:3)/glv.min,'-.'), ylabel('\it\phi\rm / \prime'); grid on
subplot(222),plot(time,Xkk(:,4:6)), hold on, plot(time,inserr(:,4:6),'-.'), ylabel('\it\delta V\rm / m/s');  grid on
subplot(223),plot(time,Xkk(:,7:9)/glv.dph), hold on, plot(time,repmat(eb,1,len)/glv.dph,'-.'), ylabel('\it\epsilon\rm / \circ/h'); grid on
subplot(224),plot(time,Xkk(:,10:12)/glv.ug), hold on, plot(time,repmat(db,1,len)/glv.ug,'-.'), ylabel('\it\nabla \rm / \mug');  grid on
xlabel('\itt\rm / s'); 
figure,
subplot(221),plot(time,Xkk(:,13:15)/glv.deg), hold on, plot(time,repmat(mub,1,len)/glv.deg,'-.'), ylabel('\it\mu \rm / \circ');  grid on
subplot(222),plot(time,Xkk(:,16:18)/glv.min), hold on, plot(time,thetak/glv.min,'-.'), ylabel('\it\theta \rm / \circ/s');  grid on
subplot(223),plot(time,Xkk(:,19:21)/glv.deg), hold on, plot(time,omegak/glv.deg,'-.'), ylabel('\it\omega \rm / \circ/s');  grid on
xlabel('\itt\rm / s'); 