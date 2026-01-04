clc
clear all
a=1;
p=1;
m=0;
po = 'D:\AR-11476\unmap\';
t1 = dir('D:\AR-11476\unmap\*.fits');
%% value
for i=1 %:length(t1)
    disp(i)
    im = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
DSUN_REF,RSUN_REF,RSUN_OBS,B0] =glob_cvladebi(in);
R=RSUN_OBS/CDELT1;  %R pixelebshi
R0=RSUN_REF/1000;  % R km
r=R0/R;
k=RSUN_REF/1000;
y=RSUN_OBS/CDELT1;
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,...
 S,s1,gama,x_scale,y_scale] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,B0,a);
        
S1(i)=sum(sum(S));
Sn=size(S);
Area_undep(i)=sum(sum(b_ind.*(k/y)^2));% km^2
Area_dep=S1*(k/y)^2;% km^2
bjami(i)=sum(sum(b));
b_valjami(i)=sum(sum(b_val));
nakadi_dep(i)=sum(sum(b_val.*S.*(k/y)^2));
nakadi_unsigned_dep(i)=sum(sum(b.*S.*(k/y)^2));
nakadi_undep(i)=sum(sum(b_val.*b_ind.*(k/y)^2));
nakadi_unsigned_undep(i)=sum(sum(b.*b_ind.*(k/y)^2));
fluxbalance_dep= nakadi_dep./nakadi_unsigned_dep;
fluxbalance_undep= nakadi_undep./nakadi_unsigned_undep;
%%_____________SPOCA_________________
 [im, b_spoca,b_val_spoca,b_ind_spoca,S_spoca]=spocaa1(im, m,R,R0,CRPIX1,CRPIX2,r);
Area_spoca(i)=sum(sum(S_spoca));% km^2
nakadi_spoca(i)=sum(sum(b_val_spoca.*S_spoca));
nakadi_unsigned_spoca(i)=sum(sum(b_spoca.*S_spoca));
fluxbalance_spoca= nakadi_spoca./nakadi_unsigned_spoca;
end
 
 %% plot
t=(1:length(bjami))./5;
% % figure, plot(t,bjami./1e+3,'*', t, b_valjami./1e+3, 'r o', t, S1, 'g .'), ...
% %     title('signed and unsigned magnetic field and Area'),xlabel('time'), ylabel('A')
% % figure, plot(bjami(1:180),S1(1:180), 'x g',bjami(181:421),S1(181:421),'* r',...
% %     bjami(422:1120),S1(422:1120),'* b'), xlabel('B_signed'), ylabel('A [1e+8]')
% % figure, plot(b_valjami(1:180),S1(1:180), 'x g',b_valjami(181:421),S1(181:421),'* r',...
% %     b_valjami(422:1120),S1(422:1120),'* b'),xlabel('B_us'), ylabel('A [1e+8]')
% % figure,plot(t,nakadi./1e+8,'g *', t, nakadi_unsigned./1e+8, 'r o', t, fluxbalance./1e+8, 'b .'),...
% %      title('sind and unsidned magnetic flux, magnetic flux balance'),...
% %      xlabel('time'), ylabel('F [1e+8]')
% % % %  figure, plot(t,standart_val,'k .', t,skew_s+200,'b .', t,kurt_s+250, 'r .')
 %% plot Area
figure, plot(t,Area_dep, 'r'),xlabel('Time'), ylabel('Area'), title('our method'), hold on
 plot(t,Area_undep, 'b'),xlabel('Time'), ylabel('Area'), title('undep')
 plot(t, Area_spoca, 'g'),xlabel('Time'), ylabel('Area'), title('spoca')
