function test_align_ekf_10
% 10维状态可观测性差，误差大，请见test_align_ekf_5
    glvs
    Ts = .1;  % 仿真步长
    [qnb,vn,pos,qnb0,vn0,pos0] = nav_init([0;0;10]*glv.deg,0,34*glv.deg, [1;1;3*60]*glv.min);
    [wbib, fbsf, wnie, gn] = ImuStatic(qnb0, pos0);
    [eb, web, db, wdb] = drift_bias([1; 1; 1; 1]);
    % 滤波器参数
    Qt = diag([web; wdb(1:2); 0;0;0;0;0])^2;
    Rk = diag([0.1;0.1])^2;
    xk = zeros(10,1);
    Pk = diag([[1;1;100]*glv.deg; [1;1]; [1;1;1]*glv.dph; [1;1]*glv.mg])^2;
    Hk = zeros(2,10); Hk(1,4) = 1; Hk(2,5) = 1;
    % 线性Kalman滤波一步转移矩阵
    wN = wnie(2); wU = wnie(3); g = -gn(3);
    F = zeros(10,10);
    F(1,2) = wU; F(1,3) = -wN; F(1,6) = -1;
    F(2,1) = -wU; F(2,3) = 0; F(2,7) = -1;
    F(3,1) = wN; F(3,8) = -1;
    F(4,1) = 0; F(4,2) = -g; F(4,3) = 0;  F(4,9) = 1; F(4,10) = 0;
    F(5,1) = g; F(5,2) = 0; F(5,3) = 0;   F(5,9) = 0; F(5,10) = 1;      
    Phikk_1 = eye(10)+F*Ts;
 
    t = 600;  % 总时间长度
    len = fix(t/Ts); res=zeros(len,10);
    exk = xk; ePk = Pk; eres = res;
    
    for k=1:1:len
        [wm,vm] = ImuAddErr(wbib*Ts,fbsf*Ts,eb,web,db,wdb,Ts); wbe=wm/Ts; fbe=vm/Ts;
        qnb = qmul(qnb, rv2q( (wbe-qmulv(qconj(qnb),wnie))*Ts ));  % 姿态更新
        fn = qmulv(qnb, fbe);
        vn = vn + (fn+gn)*Ts;   % 速度更新
        % kalman
        [xk, Pk, Kk] = kalman(Phikk_1, Qt*Ts, xk, Pk, Hk, Rk, vn(1:2));
        res(k,:) = [xk(1:3)-qq2phi(qnb,qnb0); xk(4:end)]';  % 滤波估计值 - 计算平台误差
        % ekf
        Ft = Jacob(exk, wnie, fn);
        fXk_1 = fff(exk, wnie, fn, Ts);
        [exk, ePk, Kk] = ekf(eye(10)+Ft*Ts, Qt*Ts, fXk_1, ePk, Hk, Rk, vn(1:2)-Hk*fXk_1);
        eres(k,:) = [exk(1:3)-qq2afa(qnb,qnb0); exk(4:end)]';  % 滤波估计值 - 计算平台误差
        timedisp(k, Ts, 100);
    end
    time = [1:length(res)]*Ts;
    figure(1);
    subplot(3,1,1); plot(time,[res(:,1),eres(:,1)]/glv.min); ylabel('\it\delta\phi_E\rm / arcmin'); grid on
    subplot(3,1,2); plot(time,[res(:,2),eres(:,2)]/glv.min); ylabel('\it\delta\phi_N\rm / arcmin'); grid on
    subplot(3,1,3); plot(time,[res(:,3),eres(:,3)]/glv.min); ylabel('\it\delta\phi_U\rm / arcmin'); grid on
    xlabel('\itt \rm / s'); 


function F = Jacob(Xk_1, wnie, fn)
    ax = Xk_1(1); ay = Xk_1(2); az = Xk_1(3); Dx = Xk_1(9); Dy = Xk_1(10); 
    caz = cos(az); saz = sin(az);
    wN = wnie(2); wU = wnie(3); 
    fx = fn(1); fy = fn(2); fz = fn(3);
    F = zeros(10,10);
    F(1,2) = wU; F(1,3) = -caz*wN; F(1,6) = -1;
    F(2,1) = -wU; F(2,3) = saz*wN; F(2,7) = -1;
    F(3,1) = caz*wN; F(3,3) = -ax*saz*wN; F(3,8) = -1;
    F(4,1) = -saz*fz; F(4,2) = -caz*fz; F(4,3) = saz*fx+caz*fy-(-ay*saz+ax*caz)*fz-saz*Dx+caz*Dy;
        F(4,9) = caz; F(4,10) = saz;
    F(5,1) = caz*fz; F(5,2) = -saz*fz; F(5,3) = -caz*fx+saz*fy-(ay*caz+ax*saz)*fz-caz*Dx-saz*Dy;
        F(5,9) = -saz; F(5,10) = caz;
        
function fX = fff(Xk_1, wnie, fn, Ts)
    ax = Xk_1(1); ay = Xk_1(2); az = Xk_1(3); dvx = Xk_1(4); dvy = Xk_1(5);
    ex = Xk_1(6); ey = Xk_1(7); ez = Xk_1(8); Dx = Xk_1(9); Dy = Xk_1(10); 
    caz = cos(az); saz = sin(az);
    wN = wnie(2); wU = wnie(3); 
    fx = fn(1); fy = fn(2); fz = fn(3);
    fX = Xk_1;
    fX(1) = ax + (-saz*wN+ay*wU-ex)*Ts;
    fX(2) = ay + ((1-caz)*wN-ax*wU-ey)*Ts;
    fX(3) = az + (ax*caz*wN-ez)*Ts;
    fX(4) = dvx + ((1-caz)*fx+saz*fy-(ay*caz+ax*saz)*fz+caz*Dx+saz*Dy)*Ts;
    fX(5) = dvy + (-saz*fx+(1-caz)*fy-(ay*saz-ax*caz)*fz-saz*Dx+caz*Dy)*Ts;
        