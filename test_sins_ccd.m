% 静态惯导/星敏感器组合(加计零偏不可观！)
glvs
ts = 1; t = 24*3600;
L = 34*glv.deg;
g = glv.g0; R = glv.Re; tL = tan(L); secL = sec(L); wN = glv.wie*cos(L); wU = glv.wie*sin(L);
F = [0 wU -wN 0 -1/R 0 0  1 0 0 0 0  % 平台系统
    -wU 0 0 1/R 0 -wU  0  0 1 0 0 0
    wN 0 0 tL/R 0 wN   0  0 0 1 0 0
    0 -g 0 0 2*wU 0    0  0 0 0 1 0
    g 0 0 -2*wU 0 0    0  0 0 0 0 1
    0 0 0 0 1/R 0      0  0 0 0 0 0
    0 0 0 secL/R 0 0   0  0 0 0 0 0
    zeros(5,12);
];
Hk = [-eye(3), zeros(3,2), [-1 0; 0 cos(L); 0 sin(L)], zeros(3,5)]; 
eb = [1;1.1;-1]*0.01*glv.dph;  db = [1;1;1]*100*glv.ug;
phi = [-db(2)/g;db(1)/g;-eb(1)/wN]; dV = [0.1; 0.1]; dL = 0.1*glv.min; dla = 0.1*glv.min; 
X = [phi; dV; dL; dla; eb; db(1:2)];
qt = [[1;1;1]*0.001*glv.dpsh; [1;1]*10*glv.ugpsHz; zeros(7,1)];
Pk = diag([[1;1;10]*10*glv.min; [1;1]*1; [1;1]*100*glv.min; [1;1;1]*0.1*glv.dph; [1;1]*1*glv.mg])^2; %位置方差应足够大
rk = [3;3;3]*glv.sec; Rk = diag(rk)^2;
Xk = zeros(size(X));
err = zeros(t/ts,12); kk=1;
kstep=10; xkk = zeros(t/ts/kstep,12); kkk=1; zkk = zeros(t/ts/kstep,3);
Fk1 = eye(length(Pk))+F*ts; Qk1 = diag(qt)^2*ts;
Fk2 = Fk1^kstep; Qk2 = Qk1*kstep;
for k=1:ts:t
    X = Fk1*X + sqrt(ts)*qt.*randn(12,1);
    err(kk,:) = X'; kk=kk+1;
    if mod(k,kstep)==0
        Zk = Hk*X + rk.*randn(3,1)*0;
        [Xk, Pk, Kk] = kalman(Fk2, Qk2, Xk, Pk, Hk, Rk, Zk);
%         [Xk, Pk, Kk] = kalman(Fk2, Qk2, Xk, Pk, Hk(1:2,:), Rk(1:2,1:2), Zk(1:2)); %东向陀螺漂移不可观
%         [Xk, Pk, Kk] = kalman(Fk2, Qk2, Xk, Pk, Hk(1:2:end,:), Rk(1:2:end,1:2:end), Zk(1:2:end));
        xkk(kkk,:) = Xk'; zkk(kkk,:) = Zk'; kkk=kkk+1;
    end
    timedisp(k, ts, 3600);
end
figure(1)
time = [1:ts:t]/3600;
time1 = [1:kstep*ts:t]/3600;
subplot(221),plot(time,err(:,1:3)/glv.min); grid on; xlabel('t / h'); ylabel('\phi / \prime');
    hold on, plot(time1,xkk(:,1:3)/glv.min,'m');
subplot(222),plot(time,err(:,4:5)); grid on; xlabel('t / h'); ylabel('V / m/s');
    hold on, plot(time1,xkk(:,4:5),'m');
subplot(223),plot(time,err(:,6:7)/glv.min); grid on; xlabel('t / h'); ylabel('P / \prime');
    hold on, plot(time1,xkk(:,6:7)/glv.min,'m');
subplot(224),plot(time,... 
    [-err(:,1:3)+[-err(:,6),err(:,7)*cos(L),err(:,7)*sin(L)]]/glv.min); grid on
    hold on, plot(time1,zkk/glv.min+0.,'m'); % 观测中不含休拉振荡信息！
figure(2)
subplot(211),plot(time1,xkk(:,8:10)/glv.dph); grid on; xlabel('t / h'); ylabel('eb / \circ/h');
subplot(212),plot(time1,xkk(:,11:12)/glv.ug); grid on; xlabel('t / h'); ylabel('db / ug');
