clc
clear all
m=500;
 
dR = 2;
dR0 = 0.026;
po = 'E:\mat11476\';
t1 = dir('E:\mat11476\*.mat');
areacoef=(0.6*726*1e+5)^2;
for i=1:length(t1)
load([ po t1(i).name]);
R=RSUN_OBS/CDELT1;  %R pixelebshi
R0=RSUN_REF*100;  % R samtimetrebshi
%R0=w; %R pixelebshi
r=R0/R;

[im, b, b1, b_val,b_ind,S,sina,cosa,ctest,Uncert_S]=spocaa1(im, m,R,R0,CRPIX1,CRPIX2,r);
S1(i)=sum(sum(S));
uns_s(i)=sum(sum(Uncert_S));
 bjami(i)=sum(sum(b));  
 b_valjami(i)=sum(sum(b_val));
 nakadi(i)=sum(sum(areacoef*b_val.*S));
 nakadi_unsigned(i)=sum(sum(areacoef*b.*S));  
 
 
 [im, b_r, b1_r, b_val_r,b_ind_r,b_unsradial_r,...
     b_sindradial_r,S_r,sina_r,cosa_r,ctest_r,Uncert_S_r,x,y]=spocaa1_r(im, m ,R,R0,CRPIX1,CRPIX2,r);
 S1_r(i)=sum(sum(S_r));
 uns_s_r(i)=sum(sum(Uncert_S_r));
%  Uncert_S_ra(i)=(R0^2/R)*sum(sum((abs(x-CRPIX1)+abs(y-CRPIX2)...
%                            +2*(dR0/R0)*(R.^2-(x-CRPIX1).^2-(y-CRPIX2).^2)...
%                            +dR/R*(2*R^2-(x-CRPIX1).^2-(y-CRPIX2).^2))...
%                            /(R^2-(x-CRPIX1).^2-(y-CRPIX2).^2).^1.5));
 bjami_r(i)=sum(sum(b_r));  
 b_valjami_r(i)=sum(sum(b_val_r));
 nakadi_r(i)=sum(sum(areacoef*b_val_r.*S_r));
 nakadi_unsigned_r(i)=sum(sum(areacoef*b_r.*S_r));  
 
 bjami_rad(i)=sum(sum(b_unsradial_r));  
 b_valjami_rad(i)=sum(sum(b_sindradial_r));
 nakadi_rad(i)=sum(sum(areacoef*b_sindradial_r.*S_r));
 nakadi_unsigned_rad(i)=sum(sum(areacoef*b_unsradial_r.*S_r));

end

%% 

j=0;

while j<=ceil(length(S1)/10)-1
S2(j+1)=mean(S1(j+1:j+10));
unc_S2(j+1)=mean(uns_s(j+1:j+10));
bjami2(j+1)=mean(bjami(j+1:j+10));  
 b_valjami2(j+1)=mean(b_valjami(j+1:j+10));
 nakadi2(j+1)=mean(nakadi(j+1:j+10));
 nakadi_unsigned2(j+1)=mean(nakadi_unsigned(j+1:j+10));
 
 S2_r(j+1)=mean(S1_r(j+1:j+10));
 unc_S2_r(j+1)=mean( uns_s_r(j+1:j+10));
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


resalts1=[S2' unc_S2' b_valjami2' bjami2' nakadi2' nakadi_unsigned2'];
resalts2=[ds' db_valjami' dbjami' dnakadi' dnakadi_unsigned'];
resalts3=[S1' b_valjami' bjami' nakadi' nakadi_unsigned'];

resalts1_r=[S2_r' unc_S2_r' b_valjami2_r' bjami2_r' nakadi2_r' nakadi_unsigned2_r'];
resalts2_r=[ds_r' db_valjami_r' dbjami_r' dnakadi_r' dnakadi_unsigned_r'];
resalts3_r=[S1_r' b_valjami_r' bjami_r' nakadi_r' nakadi_unsigned_r'];

resalts1_rad=[b_valjami2_rad' bjami2_rad' nakadi2_rad' nakadi_unsigned2_rad'];
resalts2_rad=[db_valjami_rad' dbjami_rad' dnakadi_rad' dnakadi_unsigned_rad'];
resalts3_rad=[b_valjami_rad' bjami_rad' nakadi_rad' nakadi_unsigned_rad'];

%% 


  save -ascii ar11476spocaLOS.txt  resalts1
  save -ascii ar11476spocaLOSchange.txt  resalts2
  save -ascii ar11476spocaLOSplot.txt  resalts3
  
  save -ascii ar11476spocaRLOS.txt  resalts1_r
  save -ascii ar11476spocaRLOSchange.txt  resalts2_r
  save -ascii ar11476spocaRLOSplot.txt  resalts3_r
   
  save -ascii ar11476spocaRad.txt  resalts1_rad
  save -ascii ar11476spocaRadchange.txt  resalts2_rad
  save -ascii ar11476spocaRadplot.txt  resalts3_rad
   
   
    
      