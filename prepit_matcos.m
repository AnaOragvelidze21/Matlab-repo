clear all; %clc; %close all

% im - surati FITS file-dan. amochrili an ...;
% m -- magnituri veli threshold, raze meti unda vnaxot;
% a -- argumenti, unit (length of pixel side -- pixel, km, m or sth alse);
% p -- tu 0-ia mashin phi da theta iwereba 0, anu projections ar aketebs
% tu arada mashin projections aketebs.
tic
m = 700;
a =1; 
p = 1;
%%%%%%%%%%%%%%%%%
% po = 'E:\matfaili11476\';
% t1 = dir('E:\matfaili11476\*.mat');
po = 'E:\dam11506\';
t1 = dir('E:\dam11506\*.mat');
% po = 'E:\sunpy\';
% t1 = dir('E:\sunpy\*.mat');
% fprintf(1, '%s \n', t1.name)
%%%%%%%%%%%%%%%%%
toc

%%
tic
for i=1:length(t1)
 fprintf(' %5u \n',i)
%  disp([po t1(i).name])
    load([ po t1(i).name]);
% 
[b_im,b,b1,b_val,b_ind,x,y,phi,theta,S,alpha,salpha,gama,x_scale,y_scale]=...
        mtliani_matcos(im,m,a,p,CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
        DSUN_REF,RSUN_REF,RSUN_OBS,B0);
    
% [im,b,b1,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
%     mtliani(image,m,a,p);
    n=size(im);
    
    
% area1(i) = sum(sum(b));       % absolute value
% area2(i) = sum(sum(b1));      % absolute value with cosine
% area3(i) = sum(sum(b_val));   % real value

% area_pixel(i) = sum(sum(b_ind));     % logical (pixel number)
% area_final(i) = sum(sum(S));         % real (with deprojection)
S1(i)=sum(sum(S))
%  bjami(i)=sum(sum(b))/(n(1)*n(2));
%  b_valjami(i)=sum(sum(b_val))/(n(1)*n(2));
%  nakadi(i)=sum(sum(b_val.*S))/(n(1)*n(2));
%  nakadi1(i)=sum(sum(b.*S))/(n(1)*n(2));

% save(['dep_' num2str(i) '.mat'],'phi','theta','S','x_scale','y_scale','b','b_ind','bs');

% figure,imshow(b_ind)

end
%%%%%%%%%%%%%%%%%
toc
% A=[S1; b_valjami; bjami; nakadi; nakadi1];
%  xlswrite('ar11506B0=0m=100.xlsx',A');
% figure(1), plot(bjami), title('|B|')
% figure(2), plot(b_valjami), title('B')
% figure(3), plot(nakadi), title('B*S')
% figure(4), plot(nakadi1), title('|B|*S')
% figure(5), plot(S1), title('S')

% save ar11506B0=0m=100 nakadi nakadi1 bjami b_valjami S1 a p m