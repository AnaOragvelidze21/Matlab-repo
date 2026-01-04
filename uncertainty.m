clear, clc

% path = 'D:\Matlab_Work\MatLab\11469\HMI20120430_033337_6173.fits';
% im = fitsread(path);
% in = fitsinfo(path);
threshold = 500;
po = 'E:\mat11506\';
t1 = dir('E:\mat11506\*.mat');

% ----------------------------
%% 


for i=1:length(t1)
load([ po t1(i).name]); 
 R=RSUN_OBS/CDELT1;  %R pixelebshi

% ----------------------------
% from header (KeyWords)
 xc = CRPIX1; %in.PrimaryData.Keywords{49,2};
 yc = CRPIX2;%in.PrimaryData.Keywords{50,2}; 
% R  = in.PrimaryData.Keywords{72,2};



% ----------------------------
[S,dS] = Cveni_depr(im,threshold,xc,yc,R);
S_sum(i)  = sum(sum(S));
dS_sum(i) = sum(sum(dS));
[SPOCA_S,SPOCA_dS] = SPOCA_depr(im,threshold,xc,yc,R);
SPOCA_S_sum(i)  = sum(sum(SPOCA_S));
SPOCA_dS_sum(i) = sum(sum(SPOCA_dS));





end
%% 


j=0;
while j<=ceil(length(S_sum)/10)-1
S2(j+1)=mean(S_sum(j+1:j+10));
ds2(j+1)=mean(dS_sum(j+1:j+10));
S2_SPOCA(j+1)=mean(SPOCA_S_sum(j+1:j+10));
ds2_spoca(j+1)=mean(SPOCA_dS_sum(j+1:j+10));
j=j+1;
end

%% 

ds_dep=diff(S2)/10;
ds_spoca=diff(S2_SPOCA)/10;

%% 
result1=[S2' ds2' S2_SPOCA' ds2_spoca'];
result2=[ds_dep' ds_spoca'];


%% 
%  save -ascii ar11506deprLOS.txt  result1
%   save -ascii ar11506deprLOSchange.txt  result2










