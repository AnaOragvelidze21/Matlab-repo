% clear, clc

threshold = 500;
areacoef=1; %(0.6*726*1e+5)^2;
% ----------------------------
po = 'E:\mat11506\';
t1 = dir('E:\mat11506\*.mat');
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
S21(j+1)=mean(S_sum(j+1:j+10));
dS_sum21(j+1)=mean(dS_sum(j+1:j+10));
bjami21(j+1)=mean(bjami_sum(j+1:j+10)); 
ddb_dep21(j+1)=mean(ddb_dep(j+1:j+10));
 b_valjami21(j+1)=mean(b_valjami_sum(j+1:j+10));
 db_val_dep21(j+1)=mean(db_val_dep1(j+1:j+10));
 flux_signed21(j+1)=mean(flux_signed(j+1:j+10));
 flux_signed_unc21(j+1)=mean(flux_signed_unc(j+1:j+10));
 flux_unsigned21(j+1)=mean(flux_unsigned(j+1:j+10));
 flux_unsigned_unc21(j+1)=mean(flux_unsigned_unc(j+1:j+10));
 
 S2_r1(j+1)=mean(S_sum_r(j+1:j+10));
 dS_sum2_r1(j+1)=mean(dS_sum_r(j+1:j+10));
 bjami2_r1(j+1)=mean(bjami_sum_r(j+1:j+10));  
 ddb_dep2_r1(j+1)=mean(db_dep_r1(j+1:j+10));
 b_valjami2_r1(j+1)=mean(b_valjami_sum_r(j+1:j+10));
 db_val_dep2_r1(j+1)=mean(db_val_dep_r1(j+1:j+10));
 flux_signed2_r1(j+1)=mean(flux_signed_r(j+1:j+10));
 flux_signed_unc2_r1(j+1)=mean(flux_signed_unc_r(j+1:j+10));
 flux_unsigned2_r1(j+1)=mean(flux_unsigned_r(j+1:j+10));
 flux_unsigned_unc2_r1(j+1)=mean(flux_unsigned_unc_r(j+1:j+10));
 
 SPOCA_S21(j+1)=mean(SPOCA_S1(j+1:j+10));
 SPOCA_dS21(j+1)=mean(SPOCA_dS1(j+1:j+10));
 b_SPOCA21(j+1)=mean(b_SPOCA1(j+1:j+10));
 ddb_SPOCA21(j+1)=mean(ddb_SPOCA1(j+1:j+10));
 b_val_SPOCA21(j+1)=mean(b_val_SPOCA1(j+1:j+10));
 ddb_val_SPOCA21(j+1)=mean(ddb_val_SPOCA1(j+1:j+10));
 SPOCA_flux_signed21(j+1)=mean(SPOCA_flux_signed1(j+1:j+10));
 SPOCA_flux_signed_unc21(j+1)=mean(SPOCA_flux_signed_unc1(j+1:j+10));
 SPOCA_flux_unsigned21(j+1)=mean(SPOCA_flux_unsigned1(j+1:j+10));
 SPOCA_flux_unsigned_unc21(j+1)=mean(SPOCA_flux_unsigned_unc1(j+1:j+10));
  
 SPOCA_S2_rad21(j+1)=mean(SPOCA_S_rad1(j+1:j+10));
 SPOCA_dS2_rad21(j+1)=mean(SPOCA_dS_rad1(j+1:j+10));
 b_SPOCA_rad21(j+1)=mean(b_SPOCA_rad1(j+1:j+10));
 db_SPOCA_rad121(j+1)=mean(db_SPOCA_rad1(j+1:j+10));
 b_val_SPOCA_rad21(j+1)=mean(b_val_SPOCA_rad1(j+1:j+10));
 db_val_SPOCA_rad121(j+1)=mean(db_val_SPOCA_rad1(j+1:j+10));
 SPOCA_flux_signed_rad21(j+1)=mean(SPOCA_flux_signed_rad1(j+1:j+10));
 SPOCA_flux_signed_unc_rad21(j+1)=mean(SPOCA_flux_signed_unc_rad1(j+1:j+10));
 SPOCA_flux_unsigned_rad21(j+1)=mean(SPOCA_flux_unsigned_rad1(j+1:j+10));
 SPOCA_flux_unsigned_unc_rad21(j+1)=mean(SPOCA_flux_unsigned_unc_rad1(j+1:j+10));

j=j+1;
end
%% 

ds21=diff(S21)/10;
dsds_sum21=diff(dS_sum21)/10;
dbjami1=diff(bjami21)/10;
dddb_dep21=diff(ddb_dep21)/10;
db_valjami1=diff(b_valjami21)/10;
ddb_val_dep21=diff(db_val_dep21)/10;
dflux_signed1=diff( flux_signed21)/10;
dflux_signed_unc1=diff(flux_signed_unc21)/10;
dflux_unsigned1=diff(flux_unsigned21)/10;
dflux_unsigned_unc1=diff(flux_unsigned_unc21)/10;

ds2_r1=diff(S2_r1)/10;
dsds_sum2_r1=diff(dS_sum2_r1)/10;
dbjami_r1=diff(bjami2_r1)/10;
dddb_dep2_r1=diff(ddb_dep2_r1)/10;
db_valjami_r1=diff(b_valjami2_r1)/10;
ddb_val_dep2_r1=diff(db_val_dep2_r1)/10;
dflux_signed_r1=diff( flux_signed2_r1)/10;
dflux_signed_unc_r1=diff(flux_signed_unc2_r1)/10;
dflux_unsigned_r1=diff(flux_unsigned2_r1)/10;
dflux_unsigned_unc_r1=diff(flux_unsigned_unc2_r1)/10;

dsspoca21=diff(SPOCA_S21)/10;
dsSPOCA_dS21=diff(SPOCA_dS21)/10;
db_SPOCA21=diff(b_SPOCA21)/10;
dddb_SPOCA21=diff(ddb_SPOCA21)/10;
db_val_SPOCA21=diff(b_val_SPOCA2)/10;
dddb_val_SPOCA21=diff(ddb_val_SPOCA21)/10;
dspocaflux_signed21=diff( SPOCA_flux_signed21)/10;
dSPOCA_flux_signed_unc21=diff(SPOCA_flux_signed_unc21)/10;
dspocaflux_unsigned21=diff(SPOCA_flux_unsigned21)/10;
dSPOCA_flux_unsigned_unc21=diff(SPOCA_flux_unsigned_unc21)/10;

dsspoca2_r1=diff(SPOCA_S2_rad21)/10;
dsSPOCA_dS2_r1=diff(SPOCA_dS2_rad21)/10;
db_SPOCA_rad21=diff(b_SPOCA_rad21)/10;
ddb_SPOCA_rad121=diff(db_SPOCA_rad121)/10;
db_val_SPOCA_rad21=diff(b_val_SPOCA_rad21)/10;
ddb_val_SPOCA_rad121=diff(db_val_SPOCA_rad121)/10;
dspocaflux_signed2_r1=diff( SPOCA_flux_signed_rad21)/10;
dSPOCA_flux_signed_unc2_r1=diff(SPOCA_flux_signed_unc_rad21)/10;
dspocaflux_unsigned2_r1=diff(SPOCA_flux_unsigned_rad21)/10;
dSPOCA_flux_unsigned_unc2_r1=diff(SPOCA_flux_unsigned_unc_rad21)/10;

%% 
% plot

figure,subplot(2,2,1);
plot(ceil(length(SPOCA_S1)/10)-1,bjami2./bjami21,'g -.',ceil(length(SPOCA_S1)/10)-1,bjami2./bjami21+ddb_dep2/ddb_dep21, 'r -.',...
    ceil(length(SPOCA_S1)/10)-1,bjami2./bjami21-ddb_dep2./ddb_dep21, 'k -.')
xlabel('hour')
ylabel('|B|')
%title('????? ??????? LOS')
% 
% subplot(2,2,3);
% plot(ceil(length(SPOCA_S1)/10)-1,b_valjami2,'g -.',ceil(length(SPOCA_S1)/10)-1,b_valjami2+db_val_dep2, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,b_valjami2-db_val_dep2, 'k -.')
% xlabel('hour')
% ylabel('B')
% %title('????? ??????? LOS')
% 
% subplot(2,2,2);
% plot(ceil(length(SPOCA_S1)/10)-1,bjami2_r,'g -.',ceil(length(SPOCA_S1)/10)-1,bjami2_r+ddb_dep2_r, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,bjami2_r-ddb_dep2_r, 'k -.')
% xlabel('hour')
% ylabel('|B|')
% %title('SPoCA-? ??????? RAD')
% 
% subplot(2,2,4);
% plot(ceil(length(SPOCA_S1)/10)-1,b_valjami2_r,'g -.',ceil(length(SPOCA_S1)/10)-1,b_valjami2_r+db_val_dep2_r, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,b_valjami2_r-db_val_dep2_r, 'k -.')
% xlabel('hour')
% ylabel('B')
% %title('SPoCA-? ??????? RAD')
% 
% %% 
% 
% % area
% figure,subplot(2,2,1);
% plot(j,S_sum,'g -.',j,S_sum+dS_sum, 'r -.',...
%     j,S_sum-dS_sum, 'k -.')
% xlabel('hour')
% ylabel('S-LOS')
% % title('????? ??????? LOS')
% 
% subplot(2,2,3);
% plot(ceil(length(SPOCA_S1)/10)-1,S_sum_r,'g -.',ceil(length(SPOCA_S1)/10)-1,S_sum_r+dS_sum_r, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,S_sum_r-dS_sum_r, 'k -.')
% xlabel('hour')
% ylabel('S_rad')
% % title('????? ??????? RAD')
% 
% subplot(2,2,2);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_S1,'g -.',ceil(length(SPOCA_S1)/10)-1,SPOCA_S1+SPOCA_dS1, 'r -.',...
%    ceil(length(SPOCA_S1)/10)-1,SPOCA_S1-SPOCA_dS1, 'k -.')
% xlabel('hour')
% ylabel('S_LOS', 'fontsize',12)
% % title('SPoCA-? ??????? LOS')
% 
% subplot(2,2,4);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_S_rad1,'g -.',ceil(length(SPOCA_S1)/10)-1,SPOCA_S_rad1+SPOCA_dS_rad1, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,SPOCA_S_rad1-SPOCA_dS_rad1, 'k -.')
% xlabel('hour')
% ylabel('S_rad')
% % title('SPoCA-? ??????? RAD')
% 
% %% 
% 
% % flux signed
% figure,subplot(2,2,1);
% plot(ceil(length(SPOCA_S1)/10)-1,flux_signed,'g',ceil(length(SPOCA_S1)/10)-1,flux_signed+flux_signed_unc, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,flux_signed-flux_signed_unc, 'k -.')
% xlabel('?????????')
% ylabel('S*B')
% % title('????? ??????? LOS')
% 
% subplot(2,2,3);
% plot(ceil(length(SPOCA_S1)/10)-1,flux_signed_r,'g -.',ceil(length(SPOCA_S1)/10)-1,flux_signed_r+flux_signed_unc_r, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,flux_signed_r-flux_signed_unc_r, 'k -.')
% xlabel('?????????')
% ylabel('S*B')
% % title('????? ??????? LOS')

% subplot(2,2,2);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed1,'g -.',ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed1+SPOCA_flux_signed_unc1, 'r -.',...
%     ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed1-SPOCA_flux_signed_unc1, 'k -.')
% xlabel('?????????')
% ylabel('S*B')
% % title('SPoCA-? ??????? LOS')
% 
% subplot(2,2,4);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed_rad1,'g -.',ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed_rad1+SPOCA_flux_signed_unc_rad1,'r-.',...
%    ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_signed_rad1-SPOCA_flux_signed_unc_rad1, 'k-.')
% xlabel('?????????')
% ylabel('S*B')
% % title('SPoCA-? ??????? RAD')
% 
% %% 
% 
% 
% % flux unsigned
% figure,subplot(2,2,1);
% plot(ceil(length(SPOCA_S1)/10)-1,flux_unsigned,'g',ceil(length(SPOCA_S1)/10)-1,flux_unsigned+flux_unsigned_unc, 'r -.', ...
%    ceil(length(SPOCA_S1)/10)-1,flux_unsigned-flux_unsigned_unc, 'k -.')
% xlabel('?????????')
% ylabel('S*|B|')
% % title('????? ??????? LOS')
% 
% subplot(2,2,3);
% plot(ceil(length(SPOCA_S1)/10)-1,flux_unsigned_r,'g -.',ceil(length(SPOCA_S1)/10)-1,flux_unsigned_r+flux_unsigned_unc_r, 'r-.',...
%     ceil(length(SPOCA_S1)/10)-1,flux_unsigned_r-flux_unsigned_unc_r, 'k -.')
% xlabel('?????????')
% ylabel('S*|B|')
% % title('????? ??????? RAD')
% 
% subplot(2,2,2);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned1,'g -.',ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned1+SPOCA_flux_unsigned_unc1, 'r-.',...
%    ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned1-SPOCA_flux_unsigned_unc1, 'k-.' )
% xlabel('?????????')
% ylabel('S*|B|')
% % title('SPoCA-? ??????? LOS')
% 
% subplot(2,2,4);
% plot(ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned_rad1,'g-.',ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned_rad1+SPOCA_flux_unsigned_unc_rad1, 'r-.',...
%     ceil(length(SPOCA_S1)/10)-1,SPOCA_flux_unsigned_rad1-SPOCA_flux_unsigned_unc_rad1, 'k-.')
% xlabel('?????????')
% ylabel('S*|B|')
% % title('SPoCA-? ??????? RAD')





