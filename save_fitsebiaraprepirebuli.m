clear; clc; close all
%%%%% fits da .sav failebs vinaxavt ert .mat failad matlabshi
%%%%% dasamushaveblad;
% im - surati FITS file-dan. amochrili an ...;
% in - header .sav file-dan. rac sachiroa glob-cvladebistvis;
tic
%%%%%%%%%%%%%%%%%
pi = 'D:\IDL_Work\Temp\'; % saidan vigebt fits failis monacemebs
% pi1 = 'D:\header\'; % saidan vigebt .sav failis monacemebs
po = 'D:\matfaili\'; % sad vinaxavt axal .mat monacemebs
t1 = dir('D:\IDL_Work\Temp\*.fits'); % titoeuli fitsis misamarti
% t2 = dir('D:\header\*.sav'); % titoeuli .sav failis misamarti hideri
% fprintf(1, '%s \n', t1.name)
% fprintf(1, '%s \n', t2.name)
global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2  DSUN_REF RSUN_REF B0 PHI0 ASZ

%%
for i=1:length(t1)
 fprintf(' %5u \n',i)
%  disp([pi t1(i).name])
    im = fitsread([pi t1(i).name]);
      in = fitsinfo([pi t1(i).name]);
      [CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,DSUN_REF,RSUN_REF,B0,...
    PHI0,ASZ] = glob_cvladebi(in);
    
% in = restore_idl1([pi1 t2(i).name]);
% 
% B0 = double(in.P1);
% CRPIX1 = double(in.P2);
% CRPIX2 = double(in.P3);
% CRVAL1 = double(in.P4);
% CRVAL2 = double(in.P5);
% CDELT1 = double(in.P6);
% CDELT2 = double(in.P7);
% DSUN_REF = double(in.P8);
% RSUN_REF = double(in.P9);
dro = t1(i).name(1:19); % sheamowme shens FITS-ze, rom chandes dro

% saxeli - ra saxelic qvia .mat file-s, save vinaxavt file-ebs
saxeli = [po 'f' num2str(i) '.mat'];
% save(saxeli,'im','B0','CRPIX1','CRPIX2','CRVAL1','CRVAL2',...
%     'CDELT1','CDELT2','DSUN_REF','RSUN_REF','dro');
save(saxeli,'im','in');


end 

toc

