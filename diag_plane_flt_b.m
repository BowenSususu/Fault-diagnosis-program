%% 横向5个状态的故障隔离程序，转化为输出故障位置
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
%横向反馈
L=[0 0 0 0;0 0 0 1];
ba=Ba(:,1);
W=[ba Aa*ba Aa^2*ba Aa^3*ba];
K1=L/W;
Aa1=Aa+Ba*K1;
b1=Ba(:,1);
T1=[];
T2=zeros(size(Aa1));
n=length(Aa1);
a=poly(Aa1);
for k=1:size(Aa1,1)
    T1=[T1 Aa1^(k-1)*b1];
    X=diag(a(k)*ones(1,n-k+1),k-1);
    T2=T2+fliplr(X);
end
T=T1*T2;
b=[1 10 40 88 112 64];
v=b-a;
Kb=v(end:-1:2)/T;
disp(eig(Aa1-b1*Kb));

%横向状态变换
P1=[eye(2) zeros(2,1) -Ga(1:2,:)*inv(Ga(4:5,:));
zeros(3,2) [1 0 0]' [-Ga(3,:)/Ga(4:5,:);eye(2)]];
Aa1=P1*Aa;
bk=[Aa1(3,1) Aa1(3,2)]';
Ak=Aa1([1,2],[1,2])';
if rank([bk Ak*bk])<2, error('The controllability error.'); end
a=poly(Ak);
T1=[bk,Ak*bk];T2=[a(2) a(1);a(1) 0];
b=[1 4 4];
c=b-a;
k=c(end:-1:2)/(T1*T2);
P2=[eye(2) -k' zeros(2);
    zeros(3,2) eye(3)];
Aaa=P2*P1*Aa*inv(P2*P1); Baa=P2*P1*Ba;Gaa=P2*P1*Ga;
disp(eig(Aaa-Baa(:,1)*Kb*inv(P2*P1)+Baa*K1*inv(P2*P1)));
disp(Gaa);

a1=1.5;a2=3.5;
rou=a1+a2+1;
L=[-2 0 0;6 -2 0;5 4 -3];
Ak=[Aaa(1:2,1:2),zeros(2,3);Aaa(3:5,1:2),L];
Pk=lyap(Ak',eye(5));
C=[zeros(3,2) eye(3)];
F=(C*Pk*Gaa)';
disp(eig(Ak));

[t,y]=ode45(@(t,x) hor_obs(t,x,Aaa,Baa,Gaa,P1,P2,K1,Kb,rou,a1,a2),...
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
u2=K1*del_y(:,6:10)'-[Kb*del_y(:,6:10)';zeros(1,size(p_o,1))];
p_e=p_o-p;
r_e=r_o-r;
fit_e=fit_o-fit;
E=[p_e,r_e,fit_e]';
save('参数/Ey_tf.mat','E');
Z=P2*P1*[beta-beta_o,phi-phi_o,p_e,r_e,fit_e]';
sgn=zeros(2,size(E,2));
gn=zeros(5,size(E,2));
gnn=zeros(5,size(E,2));
for i=1:size(E,2)
    sgn(:,i)=-rou*F*Z(3:5,i)/norm(F*Z(3:5,i));
    gn(:,i)=Ga*sgn(:,i);
    gnn(:,i)=Gaa*sgn(:,i);
end


t=linspace(0,5,numel(beta));
figure(11)
plot(t,beta,'k','linewidth',1.5); hold on
plot(t,beta_o,'b--','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('\beta(rad)','fontsize',12);
% title('横向-侧滑角');
legend({'Actual','Observed'},'fontsize',12);
grid on;
figure(12)
plot(t,phi,'k','linewidth',1.5); hold on
plot(t,phi_o,'b--','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('\phi(rad)','fontsize',12);
% title('横向-滚转角');
legend({'Actual','Observed'},'fontsize',12);
grid on;
figure(13)
plot(t,p,'k','linewidth',1.5); hold on
plot(t,p_o,'b--','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('p(rad/s)','fontsize',12);
% title('横向-滚转角速度');
legend({'Actual','Observed'},'fontsize',12);
grid on;
figure(14)
plot(t,r,'k','linewidth',1.5); hold on
plot(t,r_o,'b--','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('r(rad/s)','fontsize',12);
% title('横向-偏航角速度');
legend({'Actual','Observed'},'fontsize',12);
grid on;
figure(15)
plot(t,fit,'k','linewidth',1.5); hold on
plot(t,fit_o,'b--','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('\zeta(rad/s)','fontsize',12);
% title('横向-偏航角速度');
legend({'Actual','Observed'},'fontsize',12);
grid on;
figure(16)
plot(t,p_e,'k','linewidth',1.5); hold on
plot(t,r_e,'b--','linewidth',1.5);
plot(t,fit_e,'g-.','linewidth',1.5);
xlabel('t(s)','fontsize',12);
ylabel('E(rad/s)','fontsize',12);
% title('横向-偏航角速度');
legend({'E_{p}','E_{r}','E_{\zeta}'},'fontsize',12);
grid on;
figure(17)
plot(t,sgn(1,:),'k','linewidth',1.5); hold on
plot(t,sgn(2,:),'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('v(rad/s)');
legend('v_{1}','v_{2}');
grid on;
figure(18)
plot(t,u2(1,:),'k','linewidth',1.5); hold on
plot(t,u2(2,:),'b--','linewidth',1.5);
xlabel('t(s)');
ylabel('U');
legend('U_{1}','U_{2}');
grid on;
figure
plot(t,gn(1,:),'linewidth',1.5,'color',[0.9 0.1 0.1]); hold on
plot(t,gn(2,:),'--','linewidth',1.5,'color',[0.1 0.9 0.1]);
plot(t,gn(3,:),'-^','linewidth',1.5,'color',[0.1 0.1 0.9]);
plot(t,gn(4,:),'-o','linewidth',1.5,'color',[0.9 0.5 0.1]);
plot(t,gn(5,:),'-*','linewidth',1.5,'color',[0.9 0.1 0.5]);
xlabel('t(s)','fontsize',12);
ylabel('f','fontsize',12);
legend({'f_{1}','f_{2}','f_{3}','f_{4}','f_{5}'},'fontsize',12);
grid on;
figure
plot(t,gnn(1,:),'linewidth',1.5,'color',[0.9 0.1 0.1]); hold on
plot(t,gnn(2,:),'--','linewidth',1.5,'color',[0.1 0.9 0.1]);
plot(t,gnn(3,:),'--','linewidth',1.5,'color',[0.1 0.1 0.9]);
plot(t,gnn(4,:),'-.','linewidth',1.5,'color',[0.9 0.5 0.1]);
plot(t,gnn(5,:),'-.','linewidth',1.5,'color',[0.9 0.1 0.5]);
xlabel('t(s)','fontsize',12);
ylabel('ft_tr','fontsize',12);
legend({'ft_{1}','ft_{2}','ft_{3}','ft_{4}','ft_{5}'},'fontsize',12);
grid on;

%%保存参数
%% 导出运行数据到TXT文件
fid = fopen('参数/data_b.txt','w');
fprintf(fid,['### This is the data file for fault type two --', ...
'constrain and wipe out perturbations ###\n']);
fprintf(fid,['variables\t beta phi p r zeta beta_o phi_o p_o r_o zeta_o ',...
    'Ep Er Ezeta v1 v2 f1 f2 f3 f4 f5 u1 u2\n']);
for i=1:1:numel(beta)
    fprintf(fid,['values\t %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f ',...
        '%.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.3f'...
        ' %.3f %.3f %.3f\n'],...
        beta(i),phi(i),p(i),r(i),fit(i),beta_o(i),phi_o(i),p_o(i),r_o(i),fit_o(i),...
        p_e(i),r_e(i),fit_e(i),sgn(1,i),sgn(2,i),gn(1,i),gn(2,i),gn(3,i),gn(4,i),...
        gn(5,i),gnn(1,i),gnn(2,i),gnn(3,i),gnn(4,i),gnn(5,i),u2(1,i),u2(2,i));
end
fclose(fid);