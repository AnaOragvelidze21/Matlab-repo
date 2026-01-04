clc
clear all
a=1;
p=1;
m=100;
po = 'D:\AR-11547\unmap\';
t1 = dir('D:\AR-11547\unmap\*.fits');
areacoef=1;  %(0.6*726*1e+5)^2;
%% value
for i=1  %:length(t1)
    disp(i)
    im = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);

RSUN_OBS=in.PrimaryData.Keywords{66,2};
DSUN_REF=in.PrimaryData.Keywords{58,2};
RSUN_REF=in.PrimaryData.Keywords{59,2};
CDELT1=in.PrimaryData.Keywords {43,2};
CDELT2=in.PrimaryData.Keywords {44,2};
CRPIX1=in.PrimaryData.Keywords{39,2};
CRPIX2=in.PrimaryData.Keywords{40,2};
CRVAL1=in.PrimaryData.Keywords{41,2};
CRVAL2=in.PrimaryData.Keywords{42,2};
B0=in.PrimaryData.Keywords{61,2};
R=RSUN_OBS/CDELT1;  %R pixelebshi
R0=RSUN_REF*100;  % R santimetrebshi
r=R0/R;
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,S,s1,gama,x_scale,...
    y_scale, x, y, theta, phi] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a);
        
S1(i)=sum(sum(S));
Sn=size(S);
Area_undep(i)=sum(sum(b_ind.*(365)^2));
n_pix(i)=sum(sum(b_ind));
bjami(i)=sum(sum(b));
b_mean(i)=bjami/n_pix;
standart(i)=std(b_mean);
skew_uns(i)=skewness(b_mean);
kurt_uns(i)=kurtosis(b_mean);
[b_indn, b_neg] = savi(im,-m);
b_negjami(i)=sum(sum(b_neg));
nakadi_neg(i)=sum(sum(b_neg))*1.33*1e+5;
%  %-----------------------------------
[b_indp, b_pos] = tetri(im,m);
b_posjami(i)=sum(sum(b_pos));
nakadi_pos(i)=sum(sum(b_pos))*1.33*1e+5;
%  %%%--------------------------------------
b_valjami(i)=sum(sum(b_val));
b_valmean(i)=b_valjami/n_pix;
nakadi(i)=sum(sum(areacoef*b_val.*S));
nakadi_unsigned(i)=sum(sum(areacoef*b.*S));
 %%____________________________________
fluxbalance= nakadi./nakadi_unsigned;
Area_jsocdata(i)=sum(sum(1.33*1e+5.* b_ind)); 
[im, b,b_val,b_ind,S,ctest,Uncert_S]=spocaa1(im, m,R,R0,CRPIX1,CRPIX2,r);
Area_spoca(i)=sum(sum(S.*365));

end
%% plot
t=(1:length(bjami))./5;
% figure, plot(t,bjami./1e+3,'*', t, b_valjami./1e+3, 'r o', t, S1, 'g .'), ...
%     title('signed and unsigned magnetic field and Area'),xlabel('time'), ylabel('A')
% figure, plot(bjami(1:180),S1(1:180), 'x g',bjami(181:421),S1(181:421),'* r',...
%     bjami(422:1120),S1(422:1120),'* b'), xlabel('B_signed'), ylabel('A [1e+8]')
% figure, plot(b_valjami(1:180),S1(1:180), 'x g',b_valjami(181:421),S1(181:421),'* r',...
%     b_valjami(422:1120),S1(422:1120),'* b'),xlabel('B_us'), ylabel('A [1e+8]')
% figure,plot(t,nakadi./1e+8,'g *', t, nakadi_unsigned./1e+8, 'r o', t, fluxbalance./1e+8, 'b .'),...
%      title('sind and unsidned magnetic flux, magnetic flux balance'),...
%      xlabel('time'), ylabel('F [1e+8]')
% % %  figure, plot(t,standart_val,'k .', t,skew_s+200,'b .', t,kurt_s+250, 'r .')
%% plot Area
figure, plot(t,S1),xlabel('Time'), ylabel('Area'), title('our method')
figure, plot(t,Area_undep),xlabel('Time'), ylabel('Area'), title('undep')
figure, plot(t, Area_spoca),xlabel('Time'), ylabel('Area'), title('spoca')
% figure, plot(t, Area_jsocdata),xlabel('Time'), ylabel('Area'), title('jsoc data')
