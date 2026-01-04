clear, clc

threshold = 500;
areacoef=1; %(0.6*726*1e+5)^2;
% ----------------------------
po = 'E:\mat11476\';
t1 = dir('E:\mat11476\*.mat');
% ----------------------------
%% 

for i=1:length(t1)
load([ po t1(i).name]); 
 R=RSUN_OBS/CDELT1;  %R pixelebshi
% ----------------------------
% from header (KeyWords)
%  xc =CRPIX1; %in.PrimaryData.Keywords{49,2};
%  yc =CRPIX2; %in.PrimaryData.Keywords{50,2}; 
% % R  = in.PrimaryData.Keywords{72,2};
% % ----------------------------
[S_dep,dS_dep,b_dep,db_dep,b_val_dep,db_val_dep] = Cveni_depr_1(im,threshold,CRPIX1,CRPIX2,R);
S_sum(i)  = sum(sum(S_dep));
dS_sum(i) = sum(sum(dS_dep));
 bjami_sum(i)=sum(sum(b_dep));
 ddb_dep(i)=sum(sum(db_dep));
 b_valjami_sum(i)=sum(sum(b_val_dep));
 db_val_dep1(i)=sum(sum(db_val_dep));
 flux_signed(i)=sum(sum(areacoef*b_val_dep.*(S_dep.*1e+10)));
 flux_signed_unc(i)=sum(sum(db_val_dep.*S_dep.*1e+10+b_val_dep.*dS_dep.*1e+10));
 flux_unsigned(i)=sum(sum(areacoef.*b_dep.*S_dep.*1e+10));
 flux_unsigned_unc(i)=sum(sum(db_dep.*S_dep.*1e+10+b_dep.*dS_dep.*1e+10));
 
 [S_dep_r,dS_dep_r,b_dep_r,db_dep_r,b_val_dep_r,db_val_dep_r] =Cveni_depr_rad(im,threshold,R,CRPIX1,CRPIX2);
 S_sum_r(i)  = sum(sum(S_dep_r));
dS_sum_r(i) = sum(sum(dS_dep_r));
 bjami_sum_r(i)=sum(sum(b_dep_r));
 db_dep_r1(i)=sum(sum(db_dep_r));
 b_valjami_sum_r(i)=sum(sum(b_val_dep_r));
 db_val_dep_r1(i)=sum(sum(db_val_dep_r));
 flux_signed_r(i)=sum(sum(areacoef*b_val_dep_r.*S_dep_r*1e+10));
 flux_signed_unc_r(i)=sum(sum(db_val_dep_r.*S_dep_r.*1e+10+b_val_dep_r.*dS_dep_r.*1e+10));
 flux_unsigned_r(i)=sum(sum(areacoef*b_dep_r.*S_dep_r*1e+10));
 flux_unsigned_unc_r(i)=sum(sum(db_dep_r.*S_dep_r.*1e+10+b_dep_r.*dS_dep_r.*1e+10));

[SPOCA_S,SPOCA_dS,b_SPOCA,db_SPOCA,b_val_SPOCA,db_val_SPOCA,sina,cosa,ctest] = SPOCA_depr_11(im,threshold,R, CRPIX1,CRPIX2);
SPOCA_S1(i)  = sum(sum(SPOCA_S));
SPOCA_dS1(i) = sum(sum(SPOCA_dS));
b_SPOCA1(i)=sum(sum(b_SPOCA));
ddb_SPOCA1(i)=sum(sum(db_SPOCA));
b_val_SPOCA1(i)=sum(sum(b_val_SPOCA));
ddb_val_SPOCA1(i)=sum(sum(db_val_SPOCA));
Sn=size(SPOCA_S);
cosn(i)=sum(sum(cosa))/(Sn(1)*Sn(2));
sinn(i)=sum(sum(sina))/(Sn(1)*Sn(2));
SPOCA_flux_signed1(i) =sum(sum(areacoef*b_val_SPOCA.*SPOCA_S*1e+10));
SPOCA_flux_signed_unc1(i)=sum(sum(db_val_SPOCA.*SPOCA_S.*1e+10+b_val_SPOCA.*SPOCA_dS.*1e+10));
SPOCA_flux_unsigned1(i) =sum(sum(areacoef*b_SPOCA.*SPOCA_S*1e+10));
SPOCA_flux_unsigned_unc1(i)=sum(sum(db_SPOCA.*SPOCA_S.*1e+10+b_SPOCA.*SPOCA_dS.*1e+10));

[SPOCA_S_rad,SPOCA_dS_rad,b_SPOCA_rad,db_SPOCA_rad,b_val_SPOCA_rad,db_val_SPOCA_rad,sina,cosa,ctest_rdep] = ...
    SPOCA_depr_rad_1(im,threshold,R,CRPIX1,CRPIX2);
SPOCA_S_rad1(i)  = sum(sum(SPOCA_S_rad));
SPOCA_dS_rad1(i) = sum(sum(SPOCA_dS_rad));
b_SPOCA_rad1(i)=sum(sum(b_SPOCA_rad));
db_SPOCA_rad1(i)=sum(sum(db_SPOCA_rad));
b_val_SPOCA_rad1(i)=sum(sum(b_val_SPOCA_rad));
db_val_SPOCA_rad1(i)=sum(sum(db_val_SPOCA_rad));
Sn=size(SPOCA_S_rad);
cosn(i)=sum(sum(cosa))/(Sn(1)*Sn(2));
sinn(i)=sum(sum(sina))/(Sn(1)*Sn(2));
SPOCA_flux_signed_rad1(i) =sum(sum(areacoef*b_val_SPOCA_rad.*SPOCA_S_rad.*1e+10));
SPOCA_flux_signed_unc_rad1(i)=sum(sum(db_val_SPOCA.*SPOCA_S_rad.*1e+10+b_val_SPOCA_rad.*SPOCA_dS_rad.*1e+10));
SPOCA_flux_unsigned_rad1(i) =sum(sum(areacoef*b_SPOCA_rad.*SPOCA_S_rad.*1e+10));
SPOCA_flux_unsigned_unc_rad1(i)=sum(sum(db_SPOCA.*SPOCA_S_rad.*1e+10+b_SPOCA_rad.*SPOCA_dS_rad.*1e+10));
end
%% 
j=0;
while j<=ceil(length(SPOCA_S1)/10)-1
S2(j+1)=mean(S_sum(j+1:j+10));
dS_sum2(j+1)=mean(dS_sum(j+1:j+10));
bjami2(j+1)=mean(bjami_sum(j+1:j+10)); 
ddb_dep2(j+1)=mean(ddb_dep(j+1:j+10));
 b_valjami2(j+1)=mean(b_valjami_sum(j+1:j+10));
 db_val_dep2(j+1)=mean(db_val_dep1(j+1:j+10));
 flux_signed2(j+1)=mean(flux_signed(j+1:j+10));
 flux_signed_unc2(j+1)=mean(flux_signed_unc(j+1:j+10));
 flux_unsigned2(j+1)=mean(flux_unsigned(j+1:j+10));
 flux_unsigned_unc2(j+1)=mean(flux_unsigned_unc(j+1:j+10));
 
 S2_r(j+1)=mean(S_sum_r(j+1:j+10));
 dS_sum2_r(j+1)=mean(dS_sum_r(j+1:j+10));
 bjami2_r(j+1)=mean(bjami_sum_r(j+1:j+10));  
 ddb_dep2_r(j+1)=mean(db_dep_r1(j+1:j+10));
 b_valjami2_r(j+1)=mean(b_valjami_sum_r(j+1:j+10));
 db_val_dep2_r(j+1)=mean(db_val_dep_r1(j+1:j+10));
 flux_signed2_r(j+1)=mean(flux_signed_r(j+1:j+10));
 flux_signed_unc2_r(j+1)=mean(flux_signed_unc_r(j+1:j+10));
 flux_unsigned2_r(j+1)=mean(flux_unsigned_r(j+1:j+10));
 flux_unsigned_unc2_r(j+1)=mean(flux_unsigned_unc_r(j+1:j+10));
 
 SPOCA_S2(j+1)=mean(SPOCA_S1(j+1:j+10));
 SPOCA_dS2(j+1)=mean(SPOCA_dS1(j+1:j+10));
 b_SPOCA2(j+1)=mean(b_SPOCA1(j+1:j+10));
 ddb_SPOCA2(j+1)=mean(ddb_SPOCA1(j+1:j+10));
 b_val_SPOCA2(j+1)=mean(b_val_SPOCA1(j+1:j+10));
 ddb_val_SPOCA2(j+1)=mean(ddb_val_SPOCA1(j+1:j+10));
 SPOCA_flux_signed2(j+1)=mean(SPOCA_flux_signed1(j+1:j+10));
 SPOCA_flux_signed_unc2(j+1)=mean(SPOCA_flux_signed_unc1(j+1:j+10));
 SPOCA_flux_unsigned2(j+1)=mean(SPOCA_flux_unsigned1(j+1:j+10));
 SPOCA_flux_unsigned_unc2(j+1)=mean(SPOCA_flux_unsigned_unc1(j+1:j+10));
  
 SPOCA_S2_rad2(j+1)=mean(SPOCA_S_rad1(j+1:j+10));
 SPOCA_dS2_rad2(j+1)=mean(SPOCA_dS_rad1(j+1:j+10));
 b_SPOCA_rad2(j+1)=mean(b_SPOCA_rad1(j+1:j+10));
 db_SPOCA_rad12(j+1)=mean(db_SPOCA_rad1(j+1:j+10));
 b_val_SPOCA_rad2(j+1)=mean(b_val_SPOCA_rad1(j+1:j+10));
 db_val_SPOCA_rad12(j+1)=mean(db_val_SPOCA_rad1(j+1:j+10));
 SPOCA_flux_signed_rad2(j+1)=mean(SPOCA_flux_signed_rad1(j+1:j+10));
 SPOCA_flux_signed_unc_rad2(j+1)=mean(SPOCA_flux_signed_unc_rad1(j+1:j+10));
 SPOCA_flux_unsigned_rad2(j+1)=mean(SPOCA_flux_unsigned_rad1(j+1:j+10));
 SPOCA_flux_unsigned_unc_rad2(j+1)=mean(SPOCA_flux_unsigned_unc_rad1(j+1:j+10));

j=j+1;
end
%% 

ds2=diff(S2)/10;
dsds_sum2=diff(dS_sum2)/10;
dbjami=diff(bjami2)/10;
dddb_dep2=diff(ddb_dep2)/10;
db_valjami=diff(b_valjami2)/10;
ddb_val_dep2=diff(db_val_dep2)/10;
dflux_signed=diff( flux_signed2)/10;
dflux_signed_unc=diff(flux_signed_unc2)/10;
dflux_unsigned=diff(flux_unsigned2)/10;
dflux_unsigned_unc=diff(flux_unsigned_unc2)/10;

ds2_r=diff(S2_r)/10;
dsds_sum2_r=diff(dS_sum2_r)/10;
dbjami_r=diff(bjami2_r)/10;
dddb_dep2_r=diff(ddb_dep2_r)/10;
db_valjami_r=diff(b_valjami2_r)/10;
ddb_val_dep2_r=diff(db_val_dep2_r)/10;
dflux_signed_r=diff( flux_signed2_r)/10;
dflux_signed_unc_r=diff(flux_signed_unc2_r)/10;
dflux_unsigned_r=diff(flux_unsigned2_r)/10;
dflux_unsigned_unc_r=diff(flux_unsigned_unc2_r)/10;

dsspoca2=diff(SPOCA_S2)/10;
dsSPOCA_dS2=diff(SPOCA_dS2)/10;
db_SPOCA2=diff(b_SPOCA2)/10;
dddb_SPOCA2=diff(ddb_SPOCA2)/10;
db_val_SPOCA2=diff(b_val_SPOCA2)/10;
dddb_val_SPOCA2=diff(ddb_val_SPOCA2)/10;
dspocaflux_signed2=diff( SPOCA_flux_signed2)/10;
dSPOCA_flux_signed_unc2=diff(SPOCA_flux_signed_unc2)/10;
dspocaflux_unsigned2=diff(SPOCA_flux_unsigned2)/10;
dSPOCA_flux_unsigned_unc2=diff(SPOCA_flux_unsigned_unc2)/10;

dsspoca2_r=diff(SPOCA_S2_rad2)/10;
dsSPOCA_dS2_r=diff(SPOCA_dS2_rad2)/10;
db_SPOCA_rad2=diff(b_SPOCA_rad2)/10;
ddb_SPOCA_rad12=diff(db_SPOCA_rad12)/10;
db_val_SPOCA_rad2=diff(b_val_SPOCA_rad2)/10;
ddb_val_SPOCA_rad12=diff(db_val_SPOCA_rad12)/10;
dspocaflux_signed2_r=diff( SPOCA_flux_signed_rad2)/10;
dSPOCA_flux_signed_unc2_r=diff(SPOCA_flux_signed_unc_rad2)/10;
dspocaflux_unsigned2_r=diff(SPOCA_flux_unsigned_rad2)/10;
dSPOCA_flux_unsigned_unc2_r=diff(SPOCA_flux_unsigned_unc_rad2)/10;
%% 

resalts1=[S2' dS_sum2' bjami2' ddb_dep2' b_valjami2' db_val_dep2' flux_signed2' flux_signed_unc2' flux_unsigned2' flux_unsigned_unc2'];
resalts2=[ds2' dsds_sum2' dbjami' dddb_dep2' db_valjami' ddb_val_dep2' dflux_signed' dflux_signed_unc' dflux_unsigned' dflux_unsigned_unc'];
% resalts3=[S_sum' dS_sum' bjami_sum' b_valjami_sum' flux_signed' flux_signed_unc' flux_unsigned' flux_unsigned_unc'];

resalts1_r=[S2_r' dS_sum2_r' bjami2_r' ddb_dep2_r' b_valjami2_r' db_val_dep2_r' flux_signed2_r' flux_signed_unc2_r' flux_unsigned2_r' flux_unsigned_unc2_r'];
resalts2_r=[ds2_r' dsds_sum2_r' dbjami_r' dddb_dep2_r' db_valjami_r' ddb_val_dep2_r' dflux_signed_r' dflux_signed_unc_r' dflux_unsigned_r' dflux_unsigned_unc_r'];
% resalts3_r=[S_sum_r' dS_sum_r' bjami_sum_r' b_valjami_sum_r' flux_signed_r' flux_signed_unc_r' flux_unsigned_r' flux_unsigned_unc_r'];

resalts_SPOCA1=[SPOCA_S2' SPOCA_dS2' SPOCA_flux_signed2' SPOCA_flux_signed_unc2' SPOCA_flux_unsigned2' SPOCA_flux_unsigned_unc2'];
resalts_SPOCA2=[dsspoca2' dsSPOCA_dS2' dspocaflux_signed2' dSPOCA_flux_signed_unc2' dspocaflux_unsigned2' dSPOCA_flux_unsigned_unc2'];
% resalts_SPOCA3=[SPOCA_S' SPOCA_dS' bjami_sum' b_valjami_sum' SPOCA_flux_signed' SPOCA_flux_signed_unc' SPOCA_flux_unsigned' SPOCA_flux_unsigned_unc'];

resalts_SPOCA1_r=[SPOCA_S2_rad2' SPOCA_dS2_rad2' SPOCA_flux_signed_rad2' SPOCA_flux_signed_unc_rad2' SPOCA_flux_unsigned_rad2' SPOCA_flux_unsigned_unc_rad2'];
resalts_SPOCA2_r=[dsspoca2_r' dsSPOCA_dS2_r' dspocaflux_signed2_r' dSPOCA_flux_signed_unc2_r' dspocaflux_unsigned2_r' dSPOCA_flux_unsigned_unc2_r'];
% resalts_SPOCA3_r=[SPOCA_S_rad' SPOCA_dS_rad' bjami_sum_r' b_valjami_sum_r' SPOCA_flux_signed_rad' SPOCA_flux_signed_unc_rad' SPOCA_flux_unsigned_rad' SPOCA_flux_unsigned_unc_rad'];



%% plot
% hold on
% subplot(2,2,1);
% plot(1:length(t1),bjami_sum,'g',1:length(t1),ddb_dep, 'r')
% xlabel('?????????')
% ylabel('|B|?? error ')
% title('????? ???????')
% 
% subplot(2,2,3);
% plot(1:length(t1),b_valjami_sum,'g',1:length(t1),db_val_dep1, 'r')
% xlabel('?????????')
% ylabel('B ?? error ')
% title('????? ???????')


%% 

% 
%  save -ascii ar11506deprLOS.txt  resalts1
%  save -ascii ar11506deprLOSchange.txt  resalts2
% %   save -ascii ar11476deprLOSplot.txt  resalts3
%   
%  save -ascii ar11506deprRLOS.txt  resalts1_r
%  save -ascii ar11506deprRLOSchange.txt  resalts2_r
% %   save -ascii ar11476deprRLOSplot.txt  resalts3_r
%   
%   save -ascii ar11506spocaLOS.txt  resalts_SPOCA1
%   save -ascii ar11506spocaLOSchange.txt  resalts_SPOCA2
% %   save -ascii ar11476spocaLOSplot.txt  resalts_SPOCA3
%   
%   save -ascii ar11506spocaRLOS.txt  resalts_SPOCA1_r
%   save -ascii ar11506spocaRLOSchange.txt  resalts_SPOCA2_r
% %   save -ascii ar11476spocaRLOSplot.txt  resalts_SPOCA3_r
% 




