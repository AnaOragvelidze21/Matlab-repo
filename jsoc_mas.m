clc
clear all
a=1;
p=1;
m=500;
po = 'D:\AR-11476\unmap\';
t1 = dir('D:\AR-11476\unmap\*.fits');
%% value
for i=1 %:2 %length(t1)
    disp(i)
    im = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
DSUN_REF,RSUN_REF,RSUN_OBS,B0] =glob_cvladebi(in);
R=RSUN_OBS/CDELT1;  %R pixelebshi
R0=RSUN_REF/1000;  % R km
r=R0/R;
k=RSUN_REF/1000;
y=RSUN_OBS/CDELT1;
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,...
 S,s1,gama,x_scale,y_scale, x, y, theta, phi] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,B0,a);

% Bndr = bwboundaries(b_ind); 
[Bndr,~,Nbo,~] = bwboundaries(b_ind);
for j=1:Nbo
    boundary=Bndr{j};
    xb=boundary(:,2);
    yb=boundary(:,1);

[gr,gn]=findGrGn(xb,yb,CRPIX1,CRPIX2,B0,R);  
BndH{j}=[gn gr];
end

% xb=Bndr(:,2);  %piqseluri centraluri dekartis x koordinata
% yb=Bndr(:,1); %piqseluri centraluri dekartis y koordinata
% [gr,gn]=findGrGn(xb,yb,CRPIX1,CRPIX2,solB,R);  %ganedisa da grZedis gamoTvla
% 
% BndH=[gn gr];   %matrica ganedisa da grZedis Semcveli
end
 
 
