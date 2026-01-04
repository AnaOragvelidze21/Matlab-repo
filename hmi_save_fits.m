clear; clc; close all
%%%%% fits da .sav failebs vinaxavt ert .mat failad matlabshi
%%%%% dasamushaveblad;
% im - surati FITS file-dan. amochrili an ...;
% in - header .sav file-dan. rac sachiroa glob-cvladebistvis;
tic
%%%%%%%%%%%%%%%%%

spoca_number='0_CH_0000023309';
spoca_name=strcat('SPoCA_v1.',spoca_number,'\')

pi =strcat('D:\Python_Folder_test-aia_2025\',spoca_name,'HMI\Crop\');% saidan vigebt fits failis monacemebs
pi1 = pi; % saidan vigebt .sav failis monacemebs
po = strcat('D:\Python_Folder_test-aia_2025\',spoca_name,'HMI\MAT\'); % sad vinaxavt axal .mat monacemebs
t1 = dir(strcat(pi,'*.fits')); % titoeuli fitsis misamarti
t2 = dir(strcat(pi,'*.sav')); % titoeuli .sav failis misamarti hideri
% fprintf(1, '%s \n', t1.name)
% fprintf(1, '%s \n', t2.name)

%%
for i=1:length(t1)
 fprintf(' %5u \n',i)
%  disp([pi t1(i).name])
    im = fitsread([pi t1(i).name]);
in = restore_idl1([pi1 t2(i).name]);

B0 = double(in.P1);
CRPIX1 = double(in.P2);
CRPIX2 = double(in.P3);
CRVAL1 = double(in.P4);
CRVAL2 = double(in.P5);
CDELT1 = double(in.P6);
CDELT2 = double(in.P7);
DSUN_REF = double(in.P8);
RSUN_REF = double(in.P9);
RSUN_OBS=double(in.P10);
dro = t1(i).name; % sheamowme shens FITS-ze, rom chandes dro

saxeli = [po dro '.mat'];


% saxeli - ra saxelic qvia .mat file-s, save vinaxavt file-ebs

save(saxeli,'im','B0','CRPIX1','CRPIX2','CRVAL1','CRVAL2',...
    'CDELT1','CDELT2','DSUN_REF','RSUN_REF','RSUN_OBS','dro');

end 

toc


