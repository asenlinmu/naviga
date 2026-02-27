clear all
glvs
load data\trj100ms.mat
[qnb,vn,pos,qnb0,vn0,pos0] = nav_init(trj_0(1,1:3)',trj_0(1,4:6)',trj_0(1,7:9)',...
                                        0*[0.5;0.5;3]*glv.min, 0.1, 10);
[eb,web,db,wdb] = drift_bias([0;1;0;1]);
[wm,vm] = ImuAddErr(trj_k(:,10:12)*Ts,trj_k(:,13:15)*Ts,eb,web,db,wdb,Ts);
n = 2;    % 子样数
kk = 1;
len = fix(length(wm)/n-1); err=zeros(len,9);
for k=1:n:len*n
    k1 = k+n-1;
    wme = wm(k:k1,:)';  % 构造多子样数据
    vme = vm(k:k1,:)';
    qnb0 = a2qnb(trj_k(k1,1:3)'); vn0=trj_k(k1,4:6)'; pos0=trj_k(k1,7:9)';  %真值
    [qnb,vn,pos]=sins(qnb,vn,pos,wme,vme,Ts); 
%     vn(3) = 0;  % 限定高度发散
    err(kk,:) = nav_err(qnb,vn,pos,qnb0,vn0,pos0)';
    kk = kk+1;
    timedisp(kk,n*Ts,100);
end
time = [1:length(err)]*Ts*n;
figure,
subplot(3,1,1),plot(time,err(:,1:3)/glv.min), ylabel('\it\phi\rm / arcmin'); grid on
subplot(3,1,2),plot(time,err(:,4:6)), ylabel('\it\delta V\rm / m/s');  grid on
subplot(3,1,3),plot(time,[err(:,7:8)*glv.Re,err(:,9)]), ylabel('\it\delta P\rm / m'); grid on
xlabel('\itt\rm / s'); 