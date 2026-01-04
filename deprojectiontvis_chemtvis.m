clear
clc

%%%%%%%%%%%%
a = 1;   % unit pixelebshi gvaqvs erteuli
m = 100; % Gauss sazgvari ris zemotac chavtvlit aqtiur regions aqtiurd

%%%%%%%%%%%%%%%%%%%%% fits-is koordinatebi

global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2...
    DSUN_REF RSUN_REF ASZ B0 PHI0
%%%%%%%%%%%%%%%%%%%%%
t = dir('E:\dam11476\*.fits'); % failshi arsebuli
%fitsebis misamarti

po = 'D:\damushavebuli monacemebi\'; % failis misamarTi

for j=1:length(t)
   im = fitsread([po t(j).name]);
   in = fitsinfo([po t(j).name]);
% fprintf('\nj = %4u\n',j)
j
  
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,ASZ,B0,PHI0] =...
    glob_cvladebi(in);
%%%%%%%%%%%%%%%%%%%%%
% figure(j), imshow(d, [-100 100])
[bs,b,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
        mtliani(im,m,a,1);
area4(j) = sum(sum(b));    
area1(j) = sum(sum(bs));       % b = |d|
area2(j) = sum(sum(b_val));   % b_val = d
area3(j) = sum(sum(b_ind));   % logical

%%%%%%%%%%%%%%%%%%%%%
%%% mteli aqtiuri regionis fartobi deprojectionis shemdeg (pixelebshi)
area_final(j) = sum(sum(S));
% magveli(j)=sum(sum(im))/492500.0;
% magnu(j)=abs(sum(sum(im))/492500.0);

% fprintf('\nReal area of the AR is equal to %6.4f pixel \n\n',ss)
% fprintf('\n? area of the AR is equal to %6.4f pixel \n\n',sss)
% fprintf('theta = %4.4f; phi = %4.4f; \n\n\n',theta0,phi0)
% aqtiuri regiois realuri fartobi km-shi
% fartobi = ss * 365; % magalitad tu 1 pixeli = 365 km

%%%%%%%%%%%%%%%%%%%%%%
%save(['depr2381_' num2str(j) '.mat'],'phi','theta','S','x_scale','y_scale','b','b_ind','bs');


end

xlswrite('areafinal.xlsx', area_final(j) );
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

