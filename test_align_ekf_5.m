function test_align_ekf_5
% 大方位失准角EKF滤波初始对准，滤波模型见我的博士后报告式(4-27)
% 由于惯性器件可观测性差，仅选三个欧拉平台误差角、两个水平速度作为状态，共五维；
% 量测是两个水平速度误差
    glvs
    Ts = .1;  % 仿真步长
    [qnb,vn,pos,qnb0,vn0,pos0] = nav_init([0;0;30]*glv.deg,0,34*glv.deg, [1;1;30*60]*glv.min);
    [wbib, fbsf, wnie, gn] = ImuStatic(qnb0, pos0);
    [eb, web, db, wdb] = drift_bias([-1; 1; 1; 1]);
    % 滤波器参数
    Qt = diag([web; wdb(1:2)])^2;
    Rk = diag([0.1;0.1])^2;
    xk = zeros(5,1);
    Pk = diag([[1;1;100]*glv.deg; [1;1]])^2;
    Hk = zeros(2,5); Hk(1,4) = 1; Hk(2,5) = 1;
    % 线性Kalman滤波的一步转移矩阵
    wN = wnie(2); wU = wnie(3); g = -gn(3);
    F = zeros(5,5);
    F(1,2) = wU; F(1,3) = -wN;
    F(2,1) = -wU; F(2,3) = 0; 
    F(3,1) = wN;
    F(4,1) = 0; F(4,2) = -g; F(4,3) = 0;
    F(5,1) = g; F(5,2) = 0; F(5,3) = 0;
    Phikk_1 = eye(5)+F*Ts;
 
    t = 600;  % 总时间长度
    len = fix(t/Ts); res=zeros(len,5); 
    exk = xk; ePk = Pk; eres = res;

    for k=1:1:len
        [wm,vm] = ImuAddErr(wbib*Ts,fbsf*Ts,eb,web,db,wdb,Ts); wbe=wm/Ts; fbe=vm/Ts;
        qnb = qmul(qnb, rv2q( (wbe-qmulv(qconj(qnb),wnie))*Ts ));  % 姿态更新
        fn = qmulv(qnb, fbe);
        vn = vn + (fn+gn)*Ts;   % 速度更新
        % kalman
        [xk, Pk, Kk] = kalman(Phikk_1, Qt*Ts, xk, Pk, Hk, Rk, vn(1:2));
        res(k,:) = [xk(1:3)-qq2afa(qnb,qnb0); vn(1:2)]';  % 滤波估计值 - 计算平台误差
        % ekf
        Ft = Jacobian(exk, wnie, fn);
        fXk_1 = get_fX(exk, wnie, fn, Ts);
        [exk, ePk, Kk] = ekf(eye(5)+Ft*Ts, Qt*Ts, fXk_1, ePk, Hk, Rk, vn(1:2)-Hk*fXk_1);
        eres(k,:) = [exk(1:3)-qq2afa(qnb,qnb0); exk(4:5)]';
        timedisp(k, Ts, 100);
    end
    time = [1:length(res)]*Ts;
    figure(1);
    subplot(3,1,1); plot(time,[res(:,1),eres(:,1)]/glv.min); ylabel('\it\delta\phi_E\rm / arcmin'); grid on
    subplot(3,1,2); plot(time,[res(:,2),eres(:,2)]/glv.min); ylabel('\it\delta\phi_N\rm / arcmin'); grid on
    subplot(3,1,3); plot(time,[res(:,3),eres(:,3)]/glv.min); ylabel('\it\delta\phi_U\rm / arcmin'); grid on
    xlabel('\itt \rm / s'); 
%     figure(2);
%     plot(time, [res(:,4:5)-eres(:,4:5)]), grid on

function F = Jacobian(Xk_1, wnie, fn)
    ax = Xk_1(1); ay = Xk_1(2); az = Xk_1(3); dvx = Xk_1(4); dvy = Xk_1(5);
    caz = cos(az); saz = sin(az);
    wN = wnie(2); wU = wnie(3); 
    fnx = fn(1); fny = fn(2); fnz = fn(3);
    F = zeros(5,5);
    F(1,2) = wU; F(1,3) = -caz*wN; 
    F(2,1) = -wU; F(2,3) = saz*wN;
    F(3,1) = caz*wN; F(3,3) = -ax*saz*wN; 
%     F(3,1) = caz*wN; F(3,2) = -saz*wN; F(3,3) = -ax*saz*wN-ay*caz*wN;
    F(4,1) = -saz*fnz; F(4,2) = -caz*fnz; F(4,3) = saz*fnx+caz*fny-(-ay*saz+ax*caz)*fnz;
    F(5,1) = caz*fnz; F(5,2) = -saz*fnz; F(5,3) = -caz*fnx+saz*fny-(ay*caz+ax*saz)*fnz;
    
function fX = get_fX(Xk_1, wnie, fn, Ts)
    ax = Xk_1(1); ay = Xk_1(2); az = Xk_1(3); dvx = Xk_1(4); dvy = Xk_1(5);
    caz = cos(az); saz = sin(az);
    wN = wnie(2); wU = wnie(3); 
    fnx = fn(1); fny = fn(2); fnz = fn(3);
    fX = Xk_1;
    fX(1) = ax + (-saz*wN+ay*wU)*Ts;
    fX(2) = ay + ((1-caz)*wN-ax*wU)*Ts;
    fX(3) = az + ax*caz*wN*Ts;   
%     fX(3) = az + (ax*caz*wN-ay*saz*wN)*Ts;
    fX(4) = dvx + ((1-caz)*fnx+saz*fny-(ay*caz+ax*saz)*fnz)*Ts;
    fX(5) = dvy + (-saz*fnx+(1-caz)*fny-(ay*saz-ax*caz)*fnz)*Ts;
