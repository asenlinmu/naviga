% 随机游走仿真
glvs
ts = 1;
t = 3600;
len = fix(t/ts);
gyro = zeros(len,3);
acc = gyro;
[eb, web, db, wdb] = drift_bias([0; 1; 0; 1]);
[gyro, acc] = ImuAddErr(gyro, acc, eb, web, db, wdb, ts);
gyro = incre(gyro, 1);
acc = incre(acc, 1);
figure(1);
tt = [1:len]*ts; gg = web(1)*sqrt(tt); aa = wdb(1)*sqrt(tt);
subplot(211), plot(tt,gyro/glv.sec,tt,[gg;-gg]/glv.sec,'m--'), grid on
title('角度随机游走'); xlabel('t / s'); ylabel('\Delta\theta / arcsec');
subplot(212), plot(tt,acc,tt,[aa;-aa],'m--'), grid on
title('速度随机游走'); xlabel('t / s'); ylabel('\DeltaV / m/s');
