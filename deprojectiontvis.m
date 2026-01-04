clear
clc

%%%%%%%%%%%%
a = 1;   % unit
m = 400; % Gauss

%%%%%%%%%%%%%%%%%%%%% fits-is koordinatebi

t = dir('D:\AR-11476\*.fits');
po = 'D:\AR-11476\';

for j=1 %:length(t)
   im = fitsread([po t(j).name]);
   in = fitsinfo([po t(j).name]);
% fprintf('\nj = %4u\n',j)
j
   % rogori AR gvinda, total; PMP or NMP
   % d = abs(d); -- total
   % d = d;  -- PMP or NMP
%    d = abs(d); 
   
% d=fitsread('D:\Matlab_Work\zdata9.fits');
% s=fitsinfo('D:\Matlab_Work\zdata9.fits');
%%%%%%%%%%%%%%%%%%%%%
global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2...
    DSUN_REF RSUN_REF ASZ B0 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,ASZ,B0,PHI0] =...
    glob_cvladebi(in);
%%%%%%%%%%%%%%%%%%%%%
% figure(j), imshow(d, [-100 100])
[bs,b,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
        mtliani(im,m,1,1);
area4(j) = sum(sum(b));    
area1(j) = sum(sum(bs));       % b = |d|
area2(j) = sum(sum(b_val));   % b_val = d
area3(j) = sum(sum(b_ind));   % logical
% fprintf('\nNumber of all pixel = %4.4f \n',sss)
% figure(j+1000),imshow(b_val)
% figure(j+100),imshow(b_ind)
% figure(j+10),imshow(b)
%%%%%%%%%%%%%%%%%%%%%
%%% mteli aqtiuri regionis fartobi deprojectionis shemdeg (pixelebshi)
area_final(j) = sum(sum(S));
% fprintf('\nReal area of the AR is equal to %6.4f pixel \n\n',ss)
% fprintf('\n? area of the AR is equal to %6.4f pixel \n\n',sss)
% fprintf('theta = %4.4f; phi = %4.4f; \n\n\n',theta0,phi0)
% aqtiuri regiois realuri fartobi km-shi
% fartobi = ss * 365; % magalitad tu 1 pixeli = 365 km

%%%%%%%%%%%%%%%%%%%%%%
save(['depr2381_' num2str(j) '.mat'],'phi','theta','S','x_scale','y_scale','b','b_ind','bs');
% save('theta_j.mat','theta');

end
% area1(end)
% area2(end)
% area3(end)
% area_final(end)

% save deprojection_bolo_2381 area1 area2 area3 area_final
% fprintf('\nReal area of the AR is equal to %6.4f pixel \n\n',ss)
% fprintf('\nNumber of all pixel = %4.4f \n',sss)

% figure, plot(area1)
% % figure, imshow(b)
% figure, plot(area2)
% % figure, imshow(b_val)
% figure, plot(area3)
% % figure, imshow(b_ind)
% figure, plot(area_final)
% % figure, imshow(S)

% save deproj_area_2381_yoveli100 area1 area2 area3 area_final

% deproj = ss;
% allpix = sss;
% save deprojection_2381 deproj allpix
% figure, plot(deproj)
% figure, plot(allpix)

