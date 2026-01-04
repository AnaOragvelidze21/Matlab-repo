clc
clear all


a1=load('ar11476deprLOS');
a2=load('ar11506deprLOS');
b1=load('ar11476deprLOSchange');
b2=load('ar11506deprLOSchange');
c1=load('ar11476deprRLOS');
c2=load('ar11506deprRLOS');
d1=load('ar11476deprRLOSchange');
d2=load('ar11506deprRLOSchange');
e1=load('ar11476spocaLOS');
e2=load('ar11506spocaLOS');
f1=load('ar11476spocaRLOS');
f2=load('ar11506spocaRLOS');
g1=load('ar11476spocaLOSchange');
g2=load('ar11506spocaLOSchange');
h1=load('ar11476spocaRLOSchange');
h2=load('ar11506spocaRLOSchange');
sb1=size(a1);
sb2=size(a2);

%%% flux
% figure,
% % subplot(221)
figure, plot((1:sb1(1))*10, a1(:,9)./a2(:,9))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|\Phi_{1}|/|\Phi_2|', 'fontsize',11)
title('|\phi_{1los}| / | \Phi_{2los} |')
% subplot(222)
figure, semilogy((1:sb1(1)-1)*10, abs(b1(:,7)./b2(:,9)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|(d\Phi_1/dt)|/|(d\Phi_2/dt)|', 'fontsize',11)
title('|(d\Phi_{1los}/dt)|/|(d\Phi_{2los}/dt)|')
% subplot(223)
figure, plot((1:sb1(1))*10, a1(:,7)./a2(:,7))
xlabel('Time(hours)', 'fontsize',11)
ylabel('\Phi_1/\Phi_2', 'fontsize',11)
title('\phi_{1los}/ \Phi_{2los}')
% subplot(224)
figure, semilogy((1:sb1(1)-1)*10, abs(b1(:,7)./b2(:,7)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(d\Phi_1/dt)/(d\Phi_2/dt)', 'fontsize',11)
title('(d\Phi_{1los}/dt)/(d\Phi_{2los}/dt)')

figure,
% subplot(221)
plot((1:sb1(1))*10, c1(:,9)./c2(:,9))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|\Phi_{1}|/|\Phi_2|', 'fontsize',11)
title('|\phi_{1rad}|/|\Phi_{2rad}|')
% subplot(222)
figure,semilogy((1:sb1(1)-1)*10, abs(d1(:,9)./d2(:,9)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|(d\Phi_1/dt)|/|(d\Phi_2/dt)|', 'fontsize',11)
title('|(d\Phi_{1rad}/dt)|/|(d\Phi_{2rad}/dt)|')

% subplot(223)
figure, plot((1:sb1(1))*10, c1(:,7)./c2(:,7))
xlabel('Time(hours)', 'fontsize',11)
ylabel('\Phi_1/\Phi_2', 'fontsize',11)
title('\phi_{1rad}/ \Phi_{2rad}')

% subplot(224)
figure,semilogy((1:sb1(1)-1)*10, abs(d1(:,7)./d2(:,7)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(d\Phi_1/dt)/(d\Phi_2/dt)', 'fontsize',11)
title('(d\Phi_{1rad}/dt)/(d\Phi_{2rad}/dt)')

%%%% area
figure,
% subplot(221)
semilogy((1:sb1(1))*10, a1(:,1)./a2(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_1/S_2', 'fontsize',11)
title('S_{1los}/S_{2los}')
% subplot(223)

figure,semilogy((1:sb1(1))*10, c1(:,1)./c2(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_1/S_{2}', 'fontsize',11)
title('S_{1rad}/S_{2rad}')
% subplot(222)
figure, semilogy((1:sb1(1)-1)*10, abs(b1(:,1)./b2(:,1)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(dS_1/dt)/(dS_2/dt)', 'fontsize',11)
title('(dS_{1los}/dt)/(dS_{2los}/dt)')

%subplot(224)
figure,semilogy((1:sb1(1)-1)*10,abs(d1(:,1)./d2(:,1)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(dS_1/dt)/(dS_2/dt)', 'fontsize',11)
title('(dS_{1rad}/dt)/(dS_{2rad}/dt)')


%% kalibreba
figure,
% subplot(221)
semilogy((1:sb1(1))*10, (a1(:,1)-e1(:,1))./e1(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_1-S_{1SPOCA}/S_{1SPOCA}', 'fontsize',10)
title('kalibreba 11476los')
% subplot(222)

figure, semilogy((1:sb1(1))*10,(c1(:,1)-f1(:,1))./f1(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_1-S_{1SPOCA}/S_{1SPOCA}', 'fontsize',10)
title('kalibreba 11476rad')
%subplot(223)
figure,semilogy((1:sb1(1))*10, (a2(:,1)-e2(:,1))./e2(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_2-S_{2SPOCA}/S_{2SPOCA}', 'fontsize',10)
title('kalibreba 11506los')
%subplot(224)
figure, semilogy((1:sb1(1))*10,(c2(:,1)-f2(:,1))./f2(:,1))
xlabel('Time(hours)', 'fontsize',11)
ylabel('S_2-S_{2SPOCA}/S_{2SPOCA}', 'fontsize',10)
title('kalibreba 11506rad')

figure,
% subplot(221)
plot((1:sb1(1))*10, a1(:,3)./a2(:,3))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|B_{1}|/|B_2|', 'fontsize',11)

% subplot(222)
figure,semilogy((1:sb1(1)-1)*10, abs(b1(:,3)./b2(:,3)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|(dB_1/dt)|/|(dB_2/dt)|', 'fontsize',11)

% subplot(223)
figure, plot((1:sb1(1))*10, a1(:,5)./a2(:,5))
xlabel('Time(hours)', 'fontsize',11)
ylabel('B_1/B_2', 'fontsize',11)

% subplot(224)
figure, semilogy((1:sb1(1)-1)*10, abs(b1(:,5)./b2(:,5)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(dB_1/dt)/(dB_2/dt)', 'fontsize',11)
% 
figure,plot((1:sb1(1))*10, c1(:,3)./c2(:,3))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|B_1|/|B_2|', 'fontsize',11)
% subplot(222)
figure, semilogy((1:sb1(1)-1)*10, abs(d1(:,3)./d2(:,3)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('|(dB_1/dt)|/|(dB_2/dt)|', 'fontsize',11)

% subplot(223)
figure, plot((1:sb1(1))*10, c1(:,5)./c2(:,5))
xlabel('Time(hours)', 'fontsize',11)
ylabel('B_1/B_2', 'fontsize',11)

% subplot(224)
figure, semilogy((1:sb1(1)-1)*10, abs(d1(:,5)./d2(:,5)))
xlabel('Time(hours)', 'fontsize',11)
ylabel('(dB_1/dt)/(dB_2/dt)', 'fontsize',11)



