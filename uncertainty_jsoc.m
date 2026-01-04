clear, clc

threshold = 100;
areacoef=1; %(0.6*726*1e+5)^2;
% ----------------------------
% po = 'E:\mat11476\';
% t1 = dir('E:\mat11476\*.mat');
t = dir('D:\AR-11476\magnitograms\*.fits');
po = 'D:\AR-11476\magnitograms\';
% ----------------------------

for i=1:length(t)
    im = fitsread([po t(i).name]);
    in = fitsinfo([po t(i).name]);
%    RSUN_OBS=in.PrimaryData.Keywords{72,2}
%    CDELT1=in.PrimeryData.Keywords{50,2}
% load([ po t(i).name]); 
%  R=RSUN_OBS/CDELT1;  %R pixelebshi
% ----------------------------
% from header (KeyWords)
%  xc =CRPIX1; %in.PrimaryData.Keywords{49,2};
%  yc =CRPIX2; %in.PrimaryData.Keywords{50,2}; 
% R  = in.PrimaryData.Keywords{72,2};
% ----------------------------
[S_dep,dS_dep,b_dep, b_val_dep] = Cveni_depr_1(im,threshold,xc,yc,R);
S_sum(i)  = sum(sum(S_dep));
dS_sum(i) = sum(sum(dS_dep));
 bjami_sum(i)=sum(sum(b_dep));
 b_valjami_sum(i)=sum(sum(b_val_dep));
 flux_signed(i)=sum(sum(areacoef*b_val_dep.*(S_dep.*1e+10)));
 flux_signed_unc(i)=sum(sum(10.*S_dep+b_val_dep.*dS_dep));
 flux_unsigned(i)=sum(sum(areacoef.*b_dep.*S_dep.*1e+10));
 flux_unsigned_unc(i)=sum(sum(10.*S_dep+b_dep.*dS_dep));
 
 [S_dep_r,dS_dep_r,b_dep_r,b_val_dep_r] =Cveni_depr_rad_1(im,threshold,R,xc,yc);
 S_sum_r(i)  = sum(sum(S_dep_r));
dS_sum_r(i) = sum(sum(dS_dep_r));
 bjami_sum_r(i)=sum(sum(b_dep_r));
 b_valjami_sum_r(i)=sum(sum(b_val_dep_r));
 flux_signed_r(i)=sum(sum(areacoef*b_val_dep_r.*S_dep_r*1e+10));
 flux_signed_unc_r(i)=sum(sum(10.*S_dep_r+b_val_dep_r.*dS_dep_r));
 flux_unsigned_r(i)=sum(sum(areacoef*b_dep_r.*S_dep_r*1e+10));
 flux_unsigned_unc_r(i)=sum(sum(10.*S_dep_r+b_dep_r.*dS_dep_r));

[SPOCA_S,SPOCA_dS,b_SPOCA,b_val_SPOCA] = SPOCA_depr_1(im,threshold,R,...
     CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0);

SPOCA_S1(i)  = sum(sum(SPOCA_S));
SPOCA_dS1(i) = sum(sum(SPOCA_dS));
SPOCA_flux_signed(i) =sum(sum(areacoef*b_val_SPOCA.*SPOCA_S*1e+10));
SPOCA_flux_signed_unc(i)=sum(sum((10*SPOCA_S)+(b_val_SPOCA.*SPOCA_dS)));
SPOCA_flux_unsigned(i) =sum(sum(areacoef*b_SPOCA.*SPOCA_S*1e+10));
SPOCA_flux_unsigned_unc(i)=sum(sum((10*SPOCA_S)+(b_SPOCA.*SPOCA_dS)));

[SPOCA_S_rad,SPOCA_dS_rad,b_SPOCA_rad,b_val_SPOCA_rad,sina,cosa] = SPOCA_depr_rad(im,threshold,xc,yc,R);
SPOCA_S_rad1(i)  = sum(sum(SPOCA_S_rad));
SPOCA_dS_rad1(i) = sum(sum(SPOCA_dS_rad));
Sn=size(SPOCA_S_rad);
cosn(i)=sum(sum(cosa))/(Sn(1)*Sn(2));
sinn(i)=sum(sum(sina))/(Sn(1)*Sn(2));
SPOCA_flux_signed_rad(i) =sum(sum(areacoef*b_val_SPOCA_rad.*SPOCA_S_rad*1e+10));
SPOCA_flux_signed_unc_rad(i)=sum(sum(10.*SPOCA_S_rad+b_val_SPOCA_rad.*SPOCA_dS_rad));
SPOCA_flux_unsigned_rad(i) =sum(sum(areacoef*b_SPOCA_rad.*SPOCA_S_rad*1e+10));
SPOCA_flux_unsigned_unc_rad(i)=sum(sum(10.*SPOCA_S_rad+b_SPOCA_rad.*SPOCA_dS_rad));
end
%% 
j=0;
while j<=ceil(length(S_sum)/10)-1
S2(j+1)=mean(S_sum(j+1:j+10));
dS_sum2(j+1)=mean(dS_sum(j+1:j+10));
bjami2(j+1)=mean(bjami_sum(j+1:j+10));  
 b_valjami2(j+1)=mean(b_valjami_sum(j+1:j+10));
 flux_signed2(j+1)=mean(flux_signed(j+1:j+10));
 flux_signed_unc2(j+1)=mean(flux_signed_unc(j+1:j+10));
 flux_unsigned2(j+1)=mean(flux_unsigned(j+1:j+10));
 flux_unsigned_unc2(j+1)=mean(flux_unsigned_unc(j+1:j+10));
 
 S2_r(j+1)=mean(S_sum_r(j+1:j+10));
 dS_sum2_r(j+1)=mean(dS_sum_r(j+1:j+10));
 bjami2_r(j+1)=mean(bjami_sum_r(j+1:j+10));  
 b_valjami2_r(j+1)=mean(b_valjami_sum_r(j+1:j+10));
 flux_signed2_r(j+1)=mean(flux_signed_r(j+1:j+10));
 flux_signed_unc2_r(j+1)=mean(flux_signed_unc_r(j+1:j+10));
 flux_unsigned2_r(j+1)=mean(flux_unsigned_r(j+1:j+10));
 flux_unsigned_unc2_r(j+1)=mean(flux_unsigned_unc_r(j+1:j+10));
 
 SPOCA_S2(j+1)=mean(SPOCA_S1(j+1:j+10));
 SPOCA_dS2(j+1)=mean(SPOCA_dS1(j+1:j+10));
 SPOCA_flux_signed2(j+1)=mean(SPOCA_flux_signed(j+1:j+10));
 SPOCA_flux_signed_unc2(j+1)=mean(SPOCA_flux_signed_unc(j+1:j+10));
 SPOCA_flux_unsigned2(j+1)=mean(SPOCA_flux_unsigned(j+1:j+10));
 SPOCA_flux_unsigned_unc2(j+1)=mean(SPOCA_flux_unsigned_unc(j+1:j+10));
  
 SPOCA_S2_r(j+1)=mean(SPOCA_S_rad1(j+1:j+10));
 SPOCA_dS2_r(j+1)=mean(SPOCA_dS_rad1(j+1:j+10));
 SPOCA_flux_signed2_r(j+1)=mean(SPOCA_flux_signed_rad(j+1:j+10));
 SPOCA_flux_signed_unc2_r(j+1)=mean(SPOCA_flux_signed_unc_rad(j+1:j+10));
 SPOCA_flux_unsigned2_r(j+1)=mean(SPOCA_flux_unsigned_rad(j+1:j+10));
 SPOCA_flux_unsigned_unc2_r(j+1)=mean(SPOCA_flux_unsigned_unc_rad(j+1:j+10));

j=j+1;
end
%% 

ds2=diff(S2)/10;
dsds_sum2=diff(dS_sum2)/10;
dbjami=diff(bjami2)/10;
db_valjami=diff(b_valjami2)/10;
dflux_signed=diff( flux_signed2)/10;
dflux_signed_unc=diff(flux_signed_unc2)/10;
dflux_unsigned=diff(flux_unsigned2)/10;
dflux_unsigned_unc=diff(flux_unsigned_unc2)/10;

ds2_r=diff(S2_r)/10;
dsds_sum2_r=diff(dS_sum2_r)/10;
dbjami_r=diff(bjami2_r)/10;
db_valjami_r=diff(b_valjami2_r)/10;
dflux_signed_r=diff( flux_signed2_r)/10;
dflux_signed_unc_r=diff(flux_signed_unc2_r)/10;
dflux_unsigned_r=diff(flux_unsigned2_r)/10;
dflux_unsigned_unc_r=diff(flux_unsigned_unc2_r)/10;

dsspoca2=diff(SPOCA_S2)/10;
dsSPOCA_dS2=diff(SPOCA_dS2)/10;
dspocaflux_signed2=diff( SPOCA_flux_signed2)/10;
dSPOCA_flux_signed_unc2=diff(SPOCA_flux_signed_unc2)/10;
dspocaflux_unsigned2=diff(SPOCA_flux_unsigned2)/10;
dSPOCA_flux_unsigned_unc2=diff(SPOCA_flux_unsigned_unc2)/10;

dsspoca2_r=diff(SPOCA_S2_r)/10;
dsSPOCA_dS2_r=diff(SPOCA_dS2_r)/10;
dspocaflux_signed2_r=diff( SPOCA_flux_signed2_r)/10;
dSPOCA_flux_signed_unc2_r=diff(SPOCA_flux_signed_unc2_r)/10;
dspocaflux_unsigned2_r=diff(SPOCA_flux_unsigned2_r)/10;
dSPOCA_flux_unsigned_unc2_r=diff(SPOCA_flux_unsigned_unc2_r)/10;
%% 

resalts1=[S2' dS_sum2' bjami2' b_valjami2' flux_signed2' flux_signed_unc2' flux_unsigned2' flux_unsigned_unc2'];
resalts2=[ds2' dsds_sum2' dbjami' db_valjami' dflux_signed' dflux_signed_unc' dflux_unsigned' dflux_unsigned_unc'];
% resalts3=[S_sum' dS_sum' bjami_sum' b_valjami_sum' flux_signed' flux_signed_unc' flux_unsigned' flux_unsigned_unc'];

resalts1_r=[S2_r' dS_sum2_r' bjami2_r' b_valjami2_r' flux_signed2_r' flux_signed_unc2_r' flux_unsigned2_r' flux_unsigned_unc2_r'];
resalts2_r=[ds2_r' dsds_sum2_r' dbjami_r' db_valjami_r' dflux_signed_r' dflux_signed_unc_r' dflux_unsigned_r' dflux_unsigned_unc_r'];
% resalts3_r=[S_sum_r' dS_sum_r' bjami_sum_r' b_valjami_sum_r' flux_signed_r' flux_signed_unc_r' flux_unsigned_r' flux_unsigned_unc_r'];

resalts_SPOCA1=[SPOCA_S2' SPOCA_dS2' SPOCA_flux_signed2' SPOCA_flux_signed_unc2' SPOCA_flux_unsigned2' SPOCA_flux_unsigned_unc2'];
resalts_SPOCA2=[dsspoca2' dsSPOCA_dS2' dspocaflux_signed2' dSPOCA_flux_signed_unc2' dspocaflux_unsigned2' dSPOCA_flux_unsigned_unc2'];
% resalts_SPOCA3=[SPOCA_S' SPOCA_dS' bjami_sum' b_valjami_sum' SPOCA_flux_signed' SPOCA_flux_signed_unc' SPOCA_flux_unsigned' SPOCA_flux_unsigned_unc'];

resalts_SPOCA1_r=[SPOCA_S2_r' SPOCA_dS2_r' SPOCA_flux_signed2_r' SPOCA_flux_signed_unc2_r' SPOCA_flux_unsigned2_r' SPOCA_flux_unsigned_unc2_r'];
resalts_SPOCA2_r=[dsspoca2_r' dsSPOCA_dS2_r' dspocaflux_signed2_r' dSPOCA_flux_signed_unc2_r' dspocaflux_unsigned2_r' dSPOCA_flux_unsigned_unc2_r'];
% resalts_SPOCA3_r=[SPOCA_S_rad' SPOCA_dS_rad' bjami_sum_r' b_valjami_sum_r' SPOCA_flux_signed_rad' SPOCA_flux_signed_unc_rad' SPOCA_flux_unsigned_rad' SPOCA_flux_unsigned_unc_rad'];





%% 


 save -ascii ar11476deprLOS.txt  resalts1
  save -ascii ar11476deprLOSchange.txt  resalts2
%   save -ascii ar11476deprLOSplot.txt  resalts3
  
  save -ascii ar11476deprRLOS.txt  resalts1_r
  save -ascii ar11476deprRLOSchange.txt  resalts2_r
%   save -ascii ar11476deprRLOSplot.txt  resalts3_r
  
   save -ascii ar11476spocaLOS.txt  resalts_SPOCA1
  save -ascii ar11476spocaLOSchange.txt  resalts_SPOCA2
%   save -ascii ar11476spocaLOSplot.txt  resalts_SPOCA3
  
  save -ascii ar11476spocaRLOS.txt  resalts_SPOCA1_r
  save -ascii ar11476spocaRLOSchange.txt  resalts_SPOCA2_r
%   save -ascii ar11476spocaRLOSplot.txt  resalts_SPOCA3_r





