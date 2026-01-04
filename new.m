clc, clear all

a=1;
p=0;
m=100;
po = 'D:\AR-11476\magnetogram\';
t1 = dir('D:\AR-11476\magnetogram\*.fits');
areacoef=1;  %(0.6*726*1e+5)^2;
%% value
for i=1:length(t1)
    disp(i)
    im = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);
% load([ po t1(i).name]); 
RSUN_OBS=in.PrimaryData.Keywords{57,2};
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
% clear S
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,S,s1,gama,x_scale,y_scale] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a);
 %% 
 %%-------------------------------------------------------
% xbins=-800:100:800;
% bh=hist(b_val(:), xbins);
% xbin1=xbins([1:8 10:end]);
% bh1=bh([1:8 10:end]);
% y=0:100:3000;
% % y=0:100:floor(max(max(bh1)));
% x=zeros(size(y));
% f=fit(xbin1.',bh1.','gauss1')
% fig=figure, plot(f), hold on
% % plot(xbin1, bh1, 'b .');
% plot(x,y, '- k')
% title(['figure ' num2str(i)]);
% saveas(fig,['figure_' num2str(i) '.jpg']);
%  close all
 %%----------------------------------------------------
S1(i)=sum(sum(S));
Sn=size(S);
% cosn(i)=sum(sum(cosa))/(Sn(1)*Sn(2));
% sinn(i)=sum(sum(sina))/(Sn(1)*Sn(2));
% S1_cm2(i)=sum(sum(r^2*S));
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
%  standart_val(i)=std(bh1);
%  skew_s(i)=skewness(bh1);
%  kurt_s(i)=kurtosis(bh1);
 nakadi(i)=sum(sum(b_val.*1.33*1e+5));
 nakadi_unsigned(i)=sum(sum(b.*1.33*1e+5));
%  nakadi(i)=sum(sum(areacoef*b_val.*S));
%  nakadi_unsigned(i)=sum(sum(areacoef*b.*S));
 %%____________________________________
 fluxbalance= nakadi./nakadi_unsigned;
 Area(i)=sum(sum(1.33*1e+5.* b_ind));

end

%% save


% save AR11153_jsoc_b_r_new bjami b_valjami b_negjami nakadi_neg b_posjami...
%     nakadi_pos nakadi  nakadi_unsigned Area  fluxbalance m b_valmean...
%     skew_s standart_val kurt_s
% 
% save AR11153_jsoc_unmap_depr_r bjami b_valjami b_negjami nakadi_neg b_posjami...
%     nakadi_pos nakadi  nakadi_unsigned S1 m

%% plot
%   t=(1:length(bjami))./5;
% figure, plot(t,bjami./1e+6,'b.', t, b_valjami./1e+6, 'r.', t, Area./1e+8, 'g.')
% %-----
% xlabel('Time','FontName','LaTex','FontWeight','bold','FontSize',46)
% ylabel('Area','FontName','LaTex','FontWeight','bold','FontSize',46)
%-----------
% title('Signed and unsigned magnetic field and Area',...
%     'FontName','LaTex','FontWeight','bold','FontSize',26)
%------
% yminimumi=min([bjami./1e+6 b_valjami./1e+6 Area./1e+8])
% ymaximumi=max([bjami./1e+6 b_valjami./1e+6 Area./1e+8])
% set(gca,'XLim',[min(t) max(t)],...
%     'YLim',[yminimumi-abs(yminimumi*0.1) ymaximumi+ymaximumi*0.1],...
%     'FontName','LaTex','FontWeight','bold','FontSize',58)
% 
% text(200,60,'(a)',...
% 'FontName','LaTex','FontWeight','bold','FontSize',46)
    
% saveas(gcf,'figure.eps','epsc')
%----------------------------------------
% figure, plot(bjami(1:180),Area(1:180), '* g',bjami(181:421),Area(181:421),'* r',...
%     bjami(422:1120),Area(422:1120),'* b'), xlabel('B_s'), ylabel('A')

%----------------------------------------

% figure, plot(b_valjami(1:180),Area(1:180), '* g',b_valjami(181:421),Area(181:421),'* r',...
%     b_valjami(422:1120),Area(422:1120),'* b'),xlabel('B_{us}'), ylabel('A')

%----------------------------------------
% figure,plot(t,nakadi./1e+8,'g *', t, nakadi_unsigned./1e+8, 'r *', t, fluxbalance, 'b *'),...
%      title('signed and unsigned magnetic flux, magnetic flux balance'),...
%      xlabel('time'), ylabel('F [1e+8]')

%---------------------------------------- 

 
 
 
% figure, plot(t,bjami./1e+4,'.', t, b_valjami./1e+4, 'r .', t,Area./1e+6, 'g .'), ...
%     title('signed and unsigned magnetic field and Area'),xlabel('time'), ylabel('A')
% figure, plot(bjami(1:100), Area(1:100), '. g',bjami(101:500), Area(101:500),'. r',...
%     bjami(501:860), Area(501:860),'. b'), xlabel('B_s'), ylabel('A')
% figure, plot(b_valjami(1:100), Area(1:100), '. g',b_valjami(101:500), Area(101:500),'. r',...
%     b_valjami(501:860), Area(501:860),'. b'),xlabel('B_{us}'), ylabel('A')
% figure,plot(t,nakadi./1e+10,'g .', t, nakadi_unsigned./1e+10, 'r .', t, fluxbalance, 'b .'),...
%      title('signed and unsigned magnetic flux, magnetic flux balance'),...
%      xlabel('time'), ylabel('F [1e+10]')
