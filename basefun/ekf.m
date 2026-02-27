function [Xk, Pk, Kk] = ekf(Phikk_1, Qk, fXk_1, Pk_1, Hk, Rk, Zk_hfX)
    if nargin<7     % 无量测时仅进行状态递推(时间更新)
        Xk = fXk_1;
        Pk = Phikk_1*Pk_1*Phikk_1'+Qk;
    else            % 有测量时滤波
        Pkk_1 = Phikk_1*Pk_1*Phikk_1' + Qk; 
        Pxz = Pkk_1*Hk';    Pzz = Hk*Pxz + Rk;     Kk = Pxz*Pzz^-1;
        Xk = fXk_1 + Kk*Zk_hfX; % 1996年，孙枫《组合导航系统》P65(3-76a)
        Pk = Pkk_1 - Kk*Pzz*Kk';
    end