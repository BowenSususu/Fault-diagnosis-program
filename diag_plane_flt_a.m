%% 横向5个状态的故障隔离程序，采用特殊的E,D系数矩阵
clear;
close all
%初值
g=9.8;

% %气动参数

Y_delta_a=0.3;
Y_delta_r=0.3;
L_delta_a=3.2;
L_delta_r=4.25;
N_delta_a=2.3;
N_delta_r=1.2;
Y_beta=0.3;
Y_p=-0.4;
Y_r=0.5;
L_beta=-2.4;
L_p=2.32;
L_r=2.33;
N_beta=2.24;
N_p=2.59;
N_r=2.67;

V_d = 500;
alpha_d = 0.3;
theta_d = 0.5;
q_d = 2;
beta_d=0.2;
phi_d=0.34;
p_d=3;
r_d=3;
x_0=[1 1 1 2]';
% y_0=[0.2 0.1 1.2 1.5 0.5 0.203 0.101 1.201 1.501 0.501]';
y_0=[0.2 0.1 1.2 1.5 0.5 0.21 0.101 1.201 1.505 0.55]';
psi_0=0.01;
h0=1000;
hd0=h0;
xg_0=20;
xg_d0=20;
yg_0=10;
yg_d0=10;
sim_step = 0.1;
V0=V_d;
mu_e=theta_d-alpha_d;
theta_e=theta_d;
%横向
Ea=[V0 0 0 0 0;
    0 1 0 0 0;
    0 0 1 0 0;
    0 0 0 1 0
    0 0 0 0 1];
Aa=Ea\[Y_beta g*cos(mu_e) Y_p Y_r-V0 0;
    0 0 cos(mu_e)/cos(theta_e) sin(mu_e)/cos(theta_e) 0;
    L_beta 0 L_p L_r 0;
    N_beta 0 N_p N_r 0
    0 0 0 0.5 -0.5];
Ba=Ea\[Y_delta_a Y_delta_r;
    0 0;
    L_delta_a L_delta_r;
    N_delta_a N_delta_r
    0 0];
Ga=Ea\[0.34 0.12
    0 0.11
    2.1 2.22
    3.1 3.02
    0.2 0.5];
Da=Ea\[0.5 0.1
    0.2 0
    0.1 0.6
    0.2 0
    0 0.4];
%横向反馈
r=rank([Ba(:,1) Aa*Ba(:,1) Aa^2*Ba(:,1) Aa^3*Ba(:,1)]);
Aaa=Aa;
if (r<4)
    L=[0 0 0 0;0 0 0 1];
    ba=Ba(:,1);
    W=[ba Aa*ba Aa^2*ba Aa^3*ba];
    K1=L/W;
    Aaa=Aa+Ba*K1;
    disp('The rank of transformed pair:');
    disp(rank([Ba(:,1) Aaa*Ba(:,1) Aaa^2*Ba(:,1) Aaa^3*Ba(:,1)]));
else
    K1=zeros(2,5);
    disp('The rank is met in first column, not transformed!');
end
b1=Ba(:,1);
T1=[];
T2=zeros(size(Aaa));
n=length(Aaa);
a=poly(Aaa);
for k=1:size(Aaa,1)
    T1=[T1 Aaa^(k-1)*b1];
    X=diag(a(k)*ones(1,n-k+1),k-1);
    T2=T2+fliplr(X);
end
T=T1*T2;
b=[1 10 40 88 112 64];
v=b-a;
Kb=v(end:-1:2)/T;
disp('反馈控制后特征根：');
disp(eig(Aaa-b1*Kb));
K=K1+[-Kb;zeros(1,5)];

%横向状态变换
Bx=Aa(3:5,1:2)';
Ax=Aa(1:2,1:2)';
r=rank([Bx(:,1) Ax*Bx(:,1)])
if (r<2)
    L=[0 0;0 0;0 1];
    ba=Bx(:,1);
    W=[ba Aa*ba];
    K1=L/W;
    Ax=Ax+Bx*K1;
    disp('The rank of transformed pair:');
    disp(rank([Bx(:,1) Ax1*Bx(:,1)]));
else
    K1=zeros(3,2);
    disp('The rank is met in first column, not transformed!');
end
b1=Bx(:,1);
T1=[];
T2=zeros(size(Ax));
n=length(Ax);
a=poly(Ax);
for k=1:size(Ax,1)
    T1=[T1 Ax^(k-1)*b1];
    X=diag(a(k)*ones(1,n-k+1),k-1);
    T2=T2+fliplr(X);
end
T=T1*T2;
b=[1 4 2];
v=b-a;
Kb=v(end:-1:2)/T;
disp(eig(Ax-b1*Kb));
Hx=[-Kb' zeros(2)]+K1';
E2=Ga(3:5,:);
Ga=[-Hx*E2;E2];
D2=Da(3:5,:);
Da=[-Hx*D2;D2];
P=[eye(2) Hx;
    zeros(3,2) eye(3)];
Aaa=P*Aa; Baa=P*Ba; Gaa=P*Ga;Daa=P*Da;
disp('特征根：');
disp(eig(Aaa(1:2,1:2)));
disp('故障系数矩阵');
disp(Gaa);
disp(Daa);
a1=4;a2=1;
rho=a1+norm(Gaa(3:5,:)\Daa(3:5,:))*a2+5;
% rho=a1+a2+1;
L=[-2 0 0;6 -2 0;5 4 -3];
Ak=[Aaa(1:2,1:2),zeros(2,3);Aaa(3:5,1:2),L];
Pk=lyap(Ak',eye(5));
C=[zeros(3,2) eye(3)];
F=(C*Pk*Gaa)';
% 
[t,y]=ode45(@(t,x) hor_obs_a(t,x,Aaa,Baa,Gaa,Daa,P,K,a1,a2,rho),...
    linspace(0,5),y_0);     %-2*b1/b1*sign(x)
del_y=y;
beta=del_y(:,1);
phi=del_y(:,2);
p=del_y(:,3);
r=del_y(:,4);
fit=del_y(:,5);
beta_o=del_y(:,6);
phi_o=del_y(:,7);
p_o=del_y(:,8);
r_o=del_y(:,9);
fit_o=del_y(:,10);
u2=K*del_y(:,6:10)';
p_e=p_o-p;
r_e=r_o-r;
fit_e=fit_o-fit;
E_cnt=[p_e,r_e,fit_e]';
save('参数/Ey_cnt.mat','E_cnt');
Xx=P*[beta-beta_o,phi-phi_o,p_e,r_e,fit_e]';
E=Xx(3:5,:);
sgn=-rho*F*E/norm(F*E);
gn=Gaa*sgn;

t=linspace(0,5,numel(beta));
figure(11)
plot(t,beta,'k','linewidth',1.5); hold on
plot(t,beta_o,'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('\beta(rad)');
% title('横向-侧滑角');
legend('Resp','Obs');
grid on;
figure(12)
plot(t,phi,'k','linewidth',1.5); hold on
plot(t,phi_o,'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('\phi(rad)');
% title('横向-滚转角');
legend('Resp','Obs');
grid on;
figure(13)
plot(t,p,'k','linewidth',1.5); hold on
plot(t,p_o,'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('p(rad/s)');
% title('横向-滚转角速度');
legend('Resp','Obs');
grid on;
figure(14)
plot(t,r,'k','linewidth',1.5); hold on
plot(t,r_o,'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('r(rad/s)');
% title('横向-偏航角速度');
legend('Resp','Obs');
grid on;
figure(15)
plot(t,fit,'k','linewidth',1.5); hold on
plot(t,fit_o,'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('fit(rad/s)');
% title('横向-偏航角速度');
legend('Resp','Obs');
grid on;
figure(16)
plot(t,p_e,'k','linewidth',1.5); hold on
plot(t,r_e,'b--','linewidth',1.5);
plot(t,fit_e,'g-.','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('E(rad/s)','fontsize',12);
% title('横向-偏航角速度');
legend({'E_{p}','E_{r}','E_{f}'},'fontsize',12);
grid on;
figure(17)
plot(t,sgn(1,:),'linewidth',1.5,'color',[0.8 0.1 0.1]); hold on
plot(t,sgn(2,:),'--','linewidth',1.5,'color',[0.1 0.4 0.8]);
xlabel('t(s)','fontsize',12);
ylabel('v(rad/s)','fontsize',12);
legend({'v_{1}','v_{2}'},'fontsize',12);
grid on;
figure
plot(t,gn(1,:),'linewidth',1.5,'color',[0.8 0.1 0.1]); hold on
plot(t,gn(2,:),'--','linewidth',1.5,'color',[0.8 0.5 0.1]);
plot(t,gn(3,:),'-*','linewidth',1.5,'color',[0.8 0.1 0.8]);
plot(t,gn(4,:),'-^','linewidth',1.5,'color',[0.1 0.1 0.8]);
plot(t,gn(5,:),'-o','linewidth',1.5,'color',[0.1 0.8 0.1]);
xlabel('t(s)','fontsize',12);
ylabel('f_v(rad/s)','fontsize',12);
legend({'f_{1}','f_{2}','f_{3}','f_{4}','f_{5}'},'fontsize',12);
grid on;

figure
plot(t,u2(1,:),'k','linewidth',1.5); hold on
plot(t,u2(2,:),'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('U');
legend('U_{1}','U_{2}');
grid on;

%% 导出运行数据到TXT文件
fid = fopen('参数/data_a.txt','w');
fprintf(fid,['### This is the data file for fault type one --', ...
'cancellation of perturbations ###\n']);
fprintf(fid,['variables\t beta phi p r zeta beta_o phi_o p_o r_o zeta_o ',...
    'Ep Er Ezeta v1 v2 f1 f2 f3 f4 f5 u1 u2\n']);
for i=1:1:numel(beta)
    fprintf(fid,['values\t %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f ',...
        '%.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f \n'],...
        beta(i),phi(i),p(i),r(i),fit(i),beta_o(i),phi_o(i),p_o(i),r_o(i),fit_o(i),...
        p_e(i),r_e(i),fit_e(i),sgn(1,i),sgn(2,i),gn(1,i),gn(2,i),gn(3,i),gn(4,i),...
        gn(5,i),u2(1,i),u2(2,i));
end
fclose(fid);