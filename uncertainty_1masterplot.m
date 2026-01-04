clear, clc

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
a=1:14;

%%% plot

% title('????????? ???? ?? ???? ?????????? ???????????')
figure,subplot(2,2,1);
plot(1:length(t1),bjami_sum,'g -.',1:length(t1),bjami_sum+ddb_dep, 'r -.',...
    1:length(t1),bjami_sum-ddb_dep, 'k -.')
xlabel('hour')
ylabel('|B|')
%title('????? ??????? LOS')

subplot(2,2,3);
plot(1:length(t1),b_valjami_sum,'g -.',1:length(t1),b_valjami_sum+db_val_dep1, 'r -.',...
    1:length(t1),b_valjami_sum-db_val_dep1, 'k -.')
xlabel('hour')
ylabel('B' )
%title('????? ??????? LOS')

subplot(2,2,2);
plot(1:length(t1),bjami_sum_r,'g -.',1:length(t1),bjami_sum_r+db_dep_r1, 'r -.',...
    1:length(t1),bjami_sum_r-db_dep_r1, 'k -.')
xlabel('hour')
ylabel('|B|')
%title('SPoCA-? ??????? RAD')

subplot(2,2,4);
plot(1:length(t1),b_valjami_sum_r,'g -.',1:length(t1),b_valjami_sum_r+db_val_dep_r1, 'r -.',...
    1:length(t1),b_valjami_sum_r-db_val_dep_r1, 'k -.')
xlabel('hour')
ylabel('B')
%title('SPoCA-? ??????? RAD')



%% cvlilebis sichqare magnvelis
figure,subplot(2,2,1);
plot(a,dbjami,'g -.',a,dbjami+dddb_dep2, 'r -.',...
    a,dbjami-dddb_dep2, 'k -.')
xlabel('hour')
ylabel('Gauss/hour')
%title('????? ??????? LOS')

subplot(2,2,3);
plot(a,db_valjami,'g -.',a,db_valjami+ddb_val_dep2, 'r -.',...
    a,db_valjami-ddb_val_dep2, 'k -.')
xlabel('hour')
ylabel('Gauss/hour')
%title('????? ??????? LOS')

subplot(2,2,2);
plot(a,dbjami_r,'g -.',a,dbjami_r+dddb_dep2_r, 'r -.',...
    a,dbjami_r-dddb_dep2_r, 'k -.')
xlabel('hour')
ylabel('Gauss/hour')
%title('SPoCA-? ??????? RAD')

subplot(2,2,4);
plot(a,db_valjami_r,'g -.',a,db_valjami_r+ddb_val_dep2_r, 'r -.',...
   a,db_valjami_r-ddb_val_dep2_r, 'k -.')
xlabel('hour')
ylabel('Gauss/hour')
%title('SPoCA-? ??????? RAD')

%% 

% area
figure,subplot(2,2,1);
plot(1:length(t1),S_sum,'g -.',1:length(t1),S_sum+dS_sum, 'r -.',...
    1:length(t1),S_sum-dS_sum, 'k -.')
xlabel('hour')
ylabel('S_L (km^2)')
% title('????? ??????? LOS')

subplot(2,2,3);
plot(1:length(t1),S_sum_r,'g -.',1:length(t1),S_sum_r+dS_sum_r, 'r -.',...
    1:length(t1),S_sum_r-dS_sum_r, 'k -.')
xlabel('hour')
ylabel('S_r (km^2)')
% title('????? ??????? RAD')

subplot(2,2,2);
plot(1:length(t1),SPOCA_S1,'g -.',1:length(t1),SPOCA_S1+SPOCA_dS1, 'r -.',...
   1:length(t1),SPOCA_S1-SPOCA_dS1, 'k -.')
xlabel('hour')
ylabel('S_L (km^2)')
% title('SPoCA-? ??????? LOS')

subplot(2,2,4);
plot(1:length(t1),SPOCA_S_rad1,'g -.',1:length(t1),SPOCA_S_rad1+SPOCA_dS_rad1, 'r -.',...
    1:length(t1),SPOCA_S_rad1-SPOCA_dS_rad1, 'k -.')
xlabel('hour')
ylabel('S_r (km^2)')
% title('SPoCA-? ??????? RAD')


%% km^2/hour
figure,subplot(2,2,1);
plot(a,ds2,'g -.',a,ds2+dsds_sum2, 'r -.',...
    a,ds2-dsds_sum2, 'k -.')
xlabel('hour')
ylabel('km^2/hour')
%title('????? ??????? LOS')

subplot(2,2,3);
plot(a,ds2_r,'g -.',a,ds2_r+dsds_sum2_r, 'r -.',...
    a,ds2_r-dsds_sum2_r, 'k -.')
xlabel('hour')
ylabel('km^2/hour')
%title('????? ??????? LOS')

subplot(2,2,2);
plot(a,dsspoca2,'g -.',a,dsspoca2+dsSPOCA_dS2, 'r -.',...
    a,dsspoca2-dsSPOCA_dS2, 'k -.')
xlabel('hour')
ylabel('km^2/hour')
%title('SPoCA-? ??????? RAD')

subplot(2,2,4);
plot(a,dsspoca2_r,'g -.',a,dsspoca2_r+dsSPOCA_dS2_r, 'r -.',...
   a,dsspoca2_r-dsSPOCA_dS2_r, 'k -.')
xlabel('hour')
ylabel('km^2/ hour')
%title('SPoCA-? ??????? RAD')

%% 

% flux signed
figure,subplot(2,2,1);
plot(1:length(t1),flux_signed,'g',1:length(t1),flux_signed+flux_signed_unc, 'r -.',...
    1:length(t1),flux_signed-flux_signed_unc, 'k -.')
xlabel('hour')
ylabel('S*B')
% title('????? ??????? LOS')

subplot(2,2,3);
plot(1:length(t1),flux_signed_r,'g -.',1:length(t1),flux_signed_r+flux_signed_unc_r, 'r -.',...
    1:length(t1),flux_signed_r-flux_signed_unc_r, 'k -.')
xlabel('hour')
ylabel('S*B')
% title('????? ??????? LOS')

subplot(2,2,2);
plot(1:length(t1),SPOCA_flux_signed1,'g -.',1:length(t1),SPOCA_flux_signed1+SPOCA_flux_signed_unc1, 'r -.',...
    1:length(t1),SPOCA_flux_signed1-SPOCA_flux_signed_unc1, 'k -.')
xlabel('hour')
ylabel('S*B')
% title('SPoCA-? ??????? LOS')

subplot(2,2,4);
plot(1:length(t1),SPOCA_flux_signed_rad1,'g -.',1:length(t1),SPOCA_flux_signed_rad1+SPOCA_flux_signed_unc_rad1,'r-.',...
    1:length(t1),SPOCA_flux_signed_rad1-SPOCA_flux_signed_unc_rad1, 'k-.')
xlabel('hour')
ylabel('S*B')
% title('SPoCA-? ??????? RAD')



%% flux signed MX/hour
figure,subplot(2,2,1);
plot(a,dflux_signed,'g -.',a,dflux_signed+dflux_signed_unc, 'r -.',...
    a,dflux_signed-dflux_signed_unc, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('????? ??????? LOS')

subplot(2,2,3);
plot(a,dflux_signed_r,'g -.',a,dflux_signed_r+dflux_signed_unc_r, 'r -.',...
    a,dflux_signed_r-dflux_signed_unc_r, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('????? ??????? LOS')

subplot(2,2,2);
plot(a,dspocaflux_signed2,'g -.',a,dspocaflux_signed2+dSPOCA_flux_signed_unc2, 'r -.',...
    a,dspocaflux_signed2-dSPOCA_flux_signed_unc2, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('SPoCA-? ??????? RAD')

subplot(2,2,4);
plot(a,dspocaflux_signed2_r,'g -.',a,dspocaflux_signed2_r+dSPOCA_flux_signed_unc2_r, 'r -.',...
   a,dspocaflux_signed2_r-dSPOCA_flux_signed_unc2_r, 'k -.')
xlabel('hour')
ylabel('Mx/ hour')
%title('SPoCA-? ??????? RAD')

%% 


% flux unsigned
figure,subplot(2,2,1);
plot(1:length(t1),flux_unsigned,'g',1:length(t1),flux_unsigned+flux_unsigned_unc, 'r -.', ...
    1:length(t1),flux_unsigned-flux_unsigned_unc, 'k -.')
xlabel('hour')
ylabel('S*|B|')
% title('????? ??????? LOS')

subplot(2,2,3);
plot(1:length(t1),flux_unsigned_r,'g -.',1:length(t1),flux_unsigned_r+flux_unsigned_unc_r, 'r-.',...
    1:length(t1),flux_unsigned_r-flux_unsigned_unc_r, 'k -.')
xlabel('hour')
ylabel('S*|B|')
% title('????? ??????? RAD')

subplot(2,2,2);
plot(1:length(t1),SPOCA_flux_unsigned1,'g -.',1:length(t1),SPOCA_flux_unsigned1+SPOCA_flux_unsigned_unc1, 'r-.',...
   1:length(t1),SPOCA_flux_unsigned1-SPOCA_flux_unsigned_unc1, 'k-.' )
xlabel('hour')
ylabel('S*|B|')
% title('SPoCA-? ??????? LOS')

subplot(2,2,4);
plot(1:length(t1),SPOCA_flux_unsigned_rad1,'g-.',1:length(t1),SPOCA_flux_unsigned_rad1+SPOCA_flux_unsigned_unc_rad1, 'r-.',...
    1:length(t1),SPOCA_flux_unsigned_rad1-SPOCA_flux_unsigned_unc_rad1, 'k-.')
xlabel('hour')
ylabel('S*|B|')
% title('SPoCA-? ??????? RAD')


%% flux unsigned MX/hour
figure,subplot(2,2,1);
plot(a,dflux_unsigned,'g -.',a,dflux_unsigned+dflux_unsigned_unc, 'r -.',...
    a,dflux_unsigned-dflux_unsigned_unc, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('????? ??????? LOS')

subplot(2,2,3);
plot(a,dflux_unsigned_r,'g -.',a,dflux_unsigned_r+dflux_unsigned_unc_r, 'r -.',...
    a,dflux_unsigned_r-dflux_unsigned_unc_r, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('????? ??????? LOS')

subplot(2,2,2);
plot(a,dspocaflux_unsigned2,'g -.',a,dspocaflux_unsigned2+dSPOCA_flux_unsigned_unc2, 'r -.',...
    a,dspocaflux_unsigned2-dSPOCA_flux_unsigned_unc2, 'k -.')
xlabel('hour')
ylabel('Mx/hour')
%title('SPoCA-? ??????? RAD')

subplot(2,2,4);
plot(a,dspocaflux_unsigned2_r,'g -.',a,dspocaflux_unsigned2_r+dSPOCA_flux_unsigned_unc2_r, 'r -.',...
   a,dspocaflux_unsigned2_r-dSPOCA_flux_unsigned_unc2_r, 'k -.')
xlabel('hour')
ylabel('Mx/ hour')
%title('SPoCA-? ??????? RAD')






