 clc
clear all

a=1;
p=1;
m=500;
po = 'E:\mat11476\';
t1 = dir('E:\mat11476\*.mat');
areacoef=(0.6*726*1e+5)^2;

for i=1:length(t1)
load([ po t1(i).name]); 
 R=RSUN_OBS/CDELT1;  %R pixelebshi
 R0=RSUN_REF*100;  % R santimetrebshi
%R0=w; %R pixelebshi
r(i)=R0/R;
clear S
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,S,s1,gama,x_scale,y_scale] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a);

S1(i)=sum(sum(S));
Sn=size(S);
cosn(i)=sum(sum(cosa))/(Sn(1)*Sn(2));
sinn(i)=sum(sum(sina))/(Sn(1)*Sn(2));
S1_cm2(i)=sum(sum(r(i)^2*S));
 bjami(i)=sum(sum(b));
 b_valjami(i)=sum(sum(b_val)); 
 nakadi(i)=sum(sum(areacoef*b_val.*S*1e+10));
 nakadi_unsigned(i)=sum(sum(areacoef*b.*S));
 
 
[image_r,b_r,b1_r,b_val_r,b_ind_r,b_unsradial1_r, b_sindradial1_r,sina_r,cosa_r,S_r,s1_r,gama_r,x_scale_r,y_scale_r] =...
    mtliani_matcos_radial(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a);

S1_r(i)=sum(sum(S_r));
S1_rcm2(i)=sum(sum(r(i)^2*S_r));
 bjami_r(i)=sum(sum(b_r));
 b_valjami_r(i)=sum(sum(b_val_r));
  nakadi_r(i)=sum(sum(areacoef*b_val_r.*S_r));
 nakadi_unsigned_r(i)=sum(sum(areacoef*b_r.*S_r));
 
  bjami_rad(i)=sum(sum(b_unsradial1_r));
 b_valjami_rad(i)=sum(sum(b_sindradial1_r));
  nakadi_rad(i)=sum(sum(areacoef*b_sindradial1_r.*S_r));
 nakadi_unsigned_rad(i)=sum(sum(areacoef*b_unsradial1_r.*S_r));
 
end



%% 

j=0;
while j<=ceil(length(S1)/10)-1
S2(j+1)=mean(S1(j+1:j+10));
r2(j+1)=mean(r(j+1:j+10));
S2_cm2(j+1)=mean(S1_cm2(j+1:j+10));
bjami2(j+1)=mean(bjami(j+1:j+10));  
 b_valjami2(j+1)=mean(b_valjami(j+1:j+10));
 nakadi2(j+1)=mean(nakadi(j+1:j+10));
 nakadi_unsigned2(j+1)=mean(nakadi_unsigned(j+1:j+10));
 
 S2_r(j+1)=mean(S1_r(j+1:j+10));
 S2_rcm2(j+1)=mean(S1_rcm2(j+1:j+10));
bjami2_r(j+1)=mean(bjami_r(j+1:j+10));  
 b_valjami2_r(j+1)=mean(b_valjami_r(j+1:j+10));
 nakadi2_r(j+1)=mean(nakadi_r(j+1:j+10));
 nakadi_unsigned2_r(j+1)=mean(nakadi_unsigned_r(j+1:j+10));
 
 bjami2_rad(j+1)=mean(bjami_rad(j+1:j+10));  
 b_valjami2_rad(j+1)=mean(b_valjami_rad(j+1:j+10));
 nakadi2_rad(j+1)=mean(nakadi_rad(j+1:j+10));
 nakadi_unsigned2_rad(j+1)=mean(nakadi_unsigned_rad(j+1:j+10));
j=j+1;
end


%% 

ds=diff(S2)/10;
dbjami=diff(bjami2)/10;
db_valjami=diff(b_valjami2)/10;
dnakadi=diff(nakadi2)/10;
dnakadi_unsigned=diff(nakadi_unsigned2)/10;

ds_r=diff(S2_r)/10;
dbjami_r=diff(bjami2_r)/10;
db_valjami_r=diff(b_valjami2_r)/10;
dnakadi_r=diff(nakadi2_r)/10;
dnakadi_unsigned_r=diff(nakadi_unsigned2_r)/10;

dbjami_rad=diff(bjami2_rad)/10;
db_valjami_rad=diff(b_valjami2_rad)/10;
dnakadi_rad=diff(nakadi2_rad)/10;
dnakadi_unsigned_rad=diff(nakadi_unsigned2_rad)/10;


resalts1=[S2' b_valjami2' bjami2' nakadi2' nakadi_unsigned2'];
resalts2=[ds' db_valjami' dbjami' dnakadi' dnakadi_unsigned'];
resalts3=[S1' b_valjami' bjami' nakadi' nakadi_unsigned'];

resalts1_r=[S2_r' b_valjami2_r' bjami2_r' nakadi2_r' nakadi_unsigned2_r'];
resalts2_r=[ds_r' db_valjami_r' dbjami_r' dnakadi_r' dnakadi_unsigned_r'];
resalts3_r=[S1_r' b_valjami_r' bjami_r' nakadi_r' nakadi_unsigned_r'];

resalts1_rad=[b_valjami2_rad' bjami2_rad' nakadi2_rad' nakadi_unsigned2_rad'];
resalts2_rad=[db_valjami_rad' dbjami_rad' dnakadi_rad' dnakadi_unsigned_rad'];
resalts3_rad=[b_valjami_rad' bjami_rad' nakadi_rad' nakadi_unsigned_rad'];
%% 


%   save -ascii ar11476deprLOS.txt  resalts1
%   save -ascii ar11476deprLOSchange.txt  resalts2
%   save -ascii ar11476deprLOSplot.txt  resalts3
%   
%   save -ascii ar11476deprRLOS.txt  resalts1_r
%   save -ascii ar11476deprRLOSchange.txt  resalts2_r
%   save -ascii ar11476deprRLOSplot.txt  resalts3_r
%    
%   save -ascii ar11476deprRad.txt  resalts1_rad
%   save -ascii ar11476deprRadchange.txt  resalts2_rad
%   save -ascii ar11476deprRadplot.txt  resalts3_rad



  
  
  
  
  
  
  
  
  


 
  
% A1=[S1;S2; b_valjami; bjami; nakadi; nakadi_unsigned];
% A2=[S1_r;S1_r; b_valjami_r; bjami_r; nakadi_r; nakadi_unsigned_r];
%  xlswrite('minar11506B0=0m=5001.xlsx',A1');
%  xlswrite('minar11506B0=0m=5002.xlsx',A2');
% % figure, plot(bjami), title('|B|')
% % figure, plot(bjami_r), title('|B_r|')
% % figure, plot(b_valjami), title('B')
% % figure, plot(b_valjami_r), title('B_r')
% % figure, plot(nakadi), title('B*S')
% % figure, plot(nakadi_r), title('B_r*S_r')
% % figure, plot( nakadi_unsigned), title('|B|*S')
% % figure, plot( nakadi_unsigned_r), title('|B_r|*S_r')
% % figure, plot(S1), title('S')
% % figure, plot(S1_r), title('S_r')
 
 