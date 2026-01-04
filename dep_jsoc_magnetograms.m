clc
clear all
a=1;
p=1;
m=100;
po = 'D:\AR-11476\AR-11476_unremapmagnetogram\';
t1 = dir('D:\AR-11476\AR-11476_unremapmagnetogram\*.fits');
areacoef=1;  %(0.6*726*1e+5)^2;
disp('end')
%% 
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
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,S,s1,gama,x_scale,y_scale] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a);
% %         for k=1:max(max(b))/100
% % [ir(:,:,k),ic(:,:,k),val(:,:,k)]=find((b>100*k) & (b<100*(k+1)))
% xbins=-800:100:800;
% bh=hist(b_val(:), xbins);
% xbin1=xbins([1:8 10:end]);
% bh1=bh([1:8 10:end]);
% y=0:100:500;
% x=zeros(size(y));
% f=fit(xbin1.',bh1.','gauss1')
% fig=figure, plot(f), hold on
% plot(xbin1, bh1, 'b');
% plot(x,y, '- k')
% 
% title(['figure ' num2str(i)]);
% saveas(fig,['figure_' num2str(i) '.jpg']);
% 

S1(i)=sum(sum(S));
Sn=size(S);
Area_undep(i)=sum(sum(b_ind.*(365)^2));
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
%  nakadi(i)=sum(sum(b_val))*1.33*1e+5;
%  nakadi_unsigned(i)=sum(sum(b))*1.33*1e+5;
 nakadi(i)=sum(sum(areacoef*b_val.*S));
 nakadi_unsigned(i)=sum(sum(areacoef*b.*S));
 %%____________________________________
 fluxbalance= nakadi./nakadi_unsigned;
 
% [image_r,b_r,b1_r,b_val_r,b_ind_r,b_unsradial1_r, b_sindradial1_r,sina_r,cosa_r,S_r,s1_r,gama_r,x_scale_r,y_scale_r] =...
%     mtliani_matcos_radial(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
%             DSUN_REF,RSUN_REF,B0,a);
% % 
% % S1_r(i)=sum(sum(S_r));
% % S1_rcm2(i)=sum(sum(r^2*S_r));
%  bjami_r(i)=sum(sum(b_r));
%  b_valjami_r(i)=sum(sum(b_val_r));
%   nakadi_r(i)=sum(sum(b_val_r))*1.33*1e+5;
%  nakadi_unsigned_r(i)=sum(sum(b_r))*1.33*1e+5;
% %   nakadi_r(i)=sum(sum(areacoef*b_val_r.*S_r));
% %  nakadi_unsigned_r(i)=sum(sum(areacoef*b_r.*S_r));
%  
%  bjami_rad(i)=sum(sum(b_unsradial1_r));
%  b_valjami_rad(i)=sum(sum(b_sindradial1_r));
%   nakadi_rad(i)=sum(sum(b_sindradial1_r))*1.33*1e+5;
%  nakadi_unsigned_rad(i)=sum(sum(b_unsradial1_r))*1.33*1e+5;
%   nakadi_rad(i)=sum(sum(areacoef*b_sindradial1_r.*S_r));
%  nakadi_unsigned_rad(i)=sum(sum(areacoef*b_unsradial1_r.*S_r));
%  
end




% save AR11476_jsoc_magnetogram bjami b_valjami b_negjami nakadi_neg b_posjami...
%     nakadi_pos nakadi  nakadi_unsigned Area  fluxbalance m
% 
% save AR11547_jsoc_unmap_depr_r bjami b_valjami b_negjami nakadi_neg b_posjami...
%     nakadi_pos nakadi  nakadi_unsigned S1 m

%% 

% j=0;
% while j<=ceil(length(S1)/10)-1
% S2(j+1)=mean(S1(j+1:j+10));
% % r2(j+1)=mean(r(j+1:j+10));
% S2_cm2(j+1)=mean(S1_cm2(j+1:j+10));
% bjami2(j+1)=mean(bjami(j+1:j+10));  
%  b_valjami2(j+1)=mean(b_valjami(j+1:j+10));
%  nakadi2(j+1)=mean(nakadi(j+1:j+10));
%  nakadi_unsigned2(j+1)=mean(nakadi_unsigned(j+1:j+10));
 
%  S2_r(j+1)=mean(S1_r(j+1:j+10));
%  S2_rcm2(j+1)=mean(S1_rcm2(j+1:j+10));
% bjami2_r(j+1)=mean(bjami_r(j+1:j+10));  
%  b_valjami2_r(j+1)=mean(b_valjami_r(j+1:j+10));
%  nakadi2_r(j+1)=mean(nakadi_r(j+1:j+10));
%  nakadi_unsigned2_r(j+1)=mean(nakadi_unsigned_r(j+1:j+10));
% %  
%  bjami2_rad(j+1)=mean(bjami_rad(j+1:j+10));  
%  b_valjami2_rad(j+1)=mean(b_valjami_rad(j+1:j+10));
%  nakadi2_rad(j+1)=mean(nakadi_rad(j+1:j+10));
%  nakadi_unsigned2_rad(j+1)=mean(nakadi_unsigned_rad(j+1:j+10));
% j=j+1;
% end


%% 
% 
% ds=diff(S2)/10;
% dbjami=diff(bjami2)/10;
% db_valjami=diff(b_valjami2)/10;
% dnakadi=diff(nakadi2)/10;
% dnakadi_unsigned=diff(nakadi_unsigned2)/10;

% ds_r=diff(S2_r)/10;
% dbjami_r=diff(bjami2_r)/10;
% db_valjami_r=diff(b_valjami2_r)/10;
% dnakadi_r=diff(nakadi2_r)/10;
% dnakadi_unsigned_r=diff(nakadi_unsigned2_r)/10;
% 
% dbjami_rad=diff(bjami2_rad)/10;
% db_valjami_rad=diff(b_valjami2_rad)/10;
% dnakadi_rad=diff(nakadi2_rad)/10;
% dnakadi_unsigned_rad=diff(nakadi_unsigned2_rad)/10;


% resalts1=[S2' b_valjami2' bjami2' nakadi2' nakadi_unsigned2'];
% resalts2=[ds' db_valjami' dbjami' dnakadi' dnakadi_unsigned'];
% resalts3=[S1' b_valjami' bjami' nakadi' nakadi_unsigned'];
% 
% resalts1_r=[S2_r' b_valjami2_r' bjami2_r' nakadi2_r' nakadi_unsigned2_r'];
% resalts2_r=[ds_r' db_valjami_r' dbjami_r' dnakadi_r' dnakadi_unsigned_r'];
% resalts3_r=[S1_r' b_valjami_r' bjami_r' nakadi_r' nakadi_unsigned_r'];
% 
% resalts1_rad=[b_valjami2_rad' bjami2_rad' nakadi2_rad' nakadi_unsigned2_rad'];
% resalts2_rad=[db_valjami_rad' dbjami_rad' dnakadi_rad' dnakadi_unsigned_rad'];
% resalts3_rad=[b_valjami_rad' bjami_rad' nakadi_rad' nakadi_unsigned_rad'];
% %% 


%   save -ascii ar11476magnetograms.txt  resalts1
%   save -ascii ar11476magnetograms.txt  resalts2
%   save -ascii ar11476magnetograms.txt  resalts3
%   
%   save -ascii ar11476deprRLOS.txt  resalts1_r
%   save -ascii ar11476deprRLOSchange.txt  resalts2_r
%   save -ascii ar11476deprRLOSplot.txt  resalts3_r
%    
%   save -ascii ar11476deprRad.txt  resalts1_rad
%   save -ascii ar11476deprRadchange.txt  resalts2_rad
%   save -ascii ar11476deprRadplot.txt  resalts3_rad
%% 

 t=(1:length(bjami))./5;
% figure, plot(t,bjami,'o',t, b_valjami, 'r .'), title('|B|and B')
% % % figure, plot(bjami_r), title('|B_r|')
% % figure, plot(t,b_valjami), title('B')
% % figure, plot(t,b_negjami), title('-B')
% % figure, plot(t,b_posjami), title('+B')
% % % % figure, plot(b_valjami_r), title('B_r')
% % figure, plot(t,nakadi), title('B*S')
% % figure, plot(t,nakadi_pos,t,abs(nakadi_neg),'--'), title('+B*S')
% % figure, plot(t,nakadi_neg), title('-B*S')
% % % figure, plot(nakadi_r), title('B_r*S_r')
% % figure, plot(t, nakadi_unsigned), title('|B|*S')
% % figure, plot( nakadi_unsigned_r), title('|B_r|*S_r')
% figure, plot(Area, '.'), title('S')
% figure, plot(S1_r), title('S_r')
% figure, plot(t, nakadi, t, nakadi_unsigned, 'r'), title('F_s and F_us')
% figure, plot(t,bjami,t, b_valjami, 'r', t, S1, 'g'), title('|B|, B and area')
% figure, plot(t, nakadi, t, nakadi_unsigned, 'r', t, fielbalance, 'g'), title('F_s and F_us')

%% 
 
% figure, plot(t,bjami./1e+3,'*', t, b_valjami./1e+3, 'r o', t, S1, 'g .'), ...
%     title('signed and unsigned magnetic field and Area'),xlabel('time'), ylabel('A')
% figure, plot(bjami(1:180),S1(1:180), 'x g',bjami(181:421),S1(181:421),'* r',...
%     bjami(422:1120),S1(422:1120),'* b'), xlabel('B_signed'), ylabel('A [1e+8]')
% figure, plot(b_valjami(1:180),S1(1:180), 'x g',b_valjami(181:421),S1(181:421),'* r',...
%     b_valjami(422:1120),S1(422:1120),'* b'),xlabel('B_us'), ylabel('A [1e+8]')
% figure,plot(t,nakadi./1e+8,'g *', t, nakadi_unsigned./1e+8, 'r o', t, fluxbalance./1e+8, 'b .'),...
%      title('sind and unsidned magnetic flux, magnetic flux balance'),...
%      xlabel('time'), ylabel('F [1e+8]')
% %  figure, plot(t,standart_val,'k .', t,skew_s+200,'b .', t,kurt_s+250, 'r .')
% % %  

% figure, plot(t,bjami./1e+3,'.', t, b_valjami./1e+3, 'r .', t,S1, 'g .'), ...
%     title('signed and unsigned magnetic field and Area'),xlabel('time'), ylabel('A')
% figure, plot(bjami(1:100), S1(1:100), '. g',bjami(101:500), S1(101:500),'. r',...
%     bjami(501:860), S1(501:860),'. b'), xlabel('B_s'), ylabel('A')
% figure, plot(b_valjami(1:100), S1(1:100), '. g',b_valjami(101:500), S1(101:500),'. r',...
%     b_valjami(501:860), S1(501:860),'. b'),xlabel('B_{us}'), ylabel('A')
% figure,plot(t,nakadi./1e+6,'g .', t, nakadi_unsigned./1e+6, 'r .', t, fluxbalance, 'b .'),...
%      title('signed and unsigned magnetic flux, magnetic flux balance'),...
%      xlabel('time'), ylabel('? [1e+6]')
