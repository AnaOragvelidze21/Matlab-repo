function [image,b,b1,b_val,b_ind,b_unsradial1_r,b_sindradial1_r,sina_r,cosa_r,S,s1,gama,x_scale,y_scale] =...
    mtliani_matcos_radial(image,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0,a)
%%% input
% image -- surati FITS file-dan. amochrili an ...;
% magnveli -- magnituri veli threshold, raze meti unda vnaxot;
% a -- argumenti, unit (length of pixel side -- pixel, km, m or sth alse);
% p -- tu 0-ia mashin phi da theta aris 0, anu projections ar aketebs
% tu p=1 mashin gvaqvs phi da theta da projections aketebs. sxva
% shemtxvevebi ar gvaqvs, anu p unda iyos 0 an 1;
%%% output
% image -- surati, romelic shedgeba 1 da 0. 1 iq sadac image > magnveli, 0
% danarchen adgilas; 
% b_val -- image values which are larger than magnveli;
% b_ind -- surati, romelic shedgeba 1 da 0. 1 iq sadac image > magnveli, 0
% danarchen adgilas;
% x -- FITS-is pixelis koordinati;
% y -- FITS-is pixelis koordinati;
% phi -- heliographic Stonyhurst coordinate;
% theta -- heliographic Stonyhurst coordinate;
% S -- shesabamisi pixelis fartobi 'a' erteulebshi;
% gama -- paralelogramis diagonalebs shoris kutxe radianebshi;
% x_scale -- shesabamisi pixelis x sigrdze deprojectionis shemdeg;
% y_scale -- shesabamisi pixelis y sigrdze deprojectionis shemdeg;
%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%
% image surati aris FITS-iad AR amochrili, gadagvyavs absolutur
% mnishvnelobebshi rom yvela pixelis intensivoba iyos dadebiti (s), shemdeg
% vedzebt im koordinatebs sadac value metia magnvelze, da mattvis vedzebt x
% da y, romlisganac vitvlit phi da thetas, da sabolood pixelis fartobs (S)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
s = abs(image);          % moduli, s=|s|
sz = size(image);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
s1 = zeros(sz);
b = zeros(sz);
b1 = zeros(sz);
b_val = zeros(sz);
b_ind = zeros(sz);
x = zeros(sz);
y = zeros(sz);
phi = zeros(sz);
theta = zeros(sz);
S = zeros(sz);
gama = zeros(sz);
x_scale = zeros(sz);
y_scale = zeros(sz);
b_unsradial1_r=zeros(sz);
b_sindradial1_r=zeros(sz);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        [phi(i,j), theta(i,j)] = anglesm(x(i,j),y(i,j),...
            CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0);
        sina_r(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R; %alpha kutxe
          cosa_r(i,j)=sqrt(1-(sina_r(i,j))^2);
%           ctest_r(i,j)=(cosa_r(i,j))^2+(sina_r(i,j))^2;
          %s1(i,j) = s(i,j);  %./cosd((cosa(i,j)));
%         s1(i,j) = s(i,j) ./ (cos(phi(i,j).*pi/180).*cos(theta(i,j).*pi/180));
        if s(i,j)/cosa_r(i,j) > m  %*(1-sina(i,j)) %&& phi(i,j)~=0 && theta(i,j)~=0
            b(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val(i,j) = image(i,j);
            b_ind(i,j) = 1;
            b_sindradial1_r(i,j)=image(i,j)/cosa_r(i,j);
            b_unsradial1_r(i,j)=s(i,j)/cosa_r(i,j);   %*(1-sina(i,j)/sqrt(2));
                [S(i,j),gama(i,j),x_scale(i,j),y_scale(i,j)] =...
                proj_parallelogramm(a, theta(i,j)*p, phi(i,j)*p);
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

function [phi, theta] = anglesm(x,y,CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,B0)
%%%%%%%%%%%% 
% vitvlit shesabamis phi da theta (x,y) pixelshi.
% jer shegvyavs FITS-is pixelis x da y koordinati, gadagvyavs
% helioprojective cartesian coordinate-shi (coordx,coordy), shemdeg 
% helioprojective cartesian --> heliographic cartesian coordinate 
% (coordxc,coordyc) --> heliographic Stonyhurst coordinate (phi,theta).
% Globaluri cvladebi amogebulia FITS-is headeridan.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2...
%     DSUN_REF RSUN_REF B0
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ASZ = 727000;
PHI0 = 0;
%%%%%%%%%%%%%%%
% SDO guide - from CCD to helioprojective-cartesian
coordx = -((x - CRPIX1) .* CDELT1 + CRVAL1);  % arcsec --> phi   
coordy = ((y - CRPIX2) .* CDELT2 + CRVAL2);   % arcsec --> theta
coordxt = coordx./3600; % gradusi
coordyt = coordy./3600; % gradusi
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% from helioprojective-cartesian to helocentric-cartesian
d1= sqrt((RSUN_REF/CDELT1/ASZ)^2 - coordx.^2 - coordy.^2);  % arcsec
d2= DSUN_REF/CDELT1/ASZ - d1;  % arcsec
% Tompson, (Eq. 16 (first))
d = sqrt(d2.^2 + coordx.^2 + coordy.^2);  % arcsec
% Tompson, (equations 15)
coordxc = d.* cos(coordyt.*pi/180) .* sin(coordxt.*pi/180);
coordyc = d.* sin(coordyt.*pi/180);
%%%%%%%%%%%%%%%%%%%%%%%%%
% (from Tompson,Eq.12)
gare = (RSUN_REF/CDELT1/ASZ)^2 - coordxc.^2 - coordyc.^2;
if gare > 0  
% If the z dimension is missing, then r = RSUN, (Tompson, Eq.12)
z = sqrt(gare); 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% from helocentric-cartesian to heliographic, (Tompson, Eq.12)
theta_HG = asin((coordyc.* cos(B0*pi/180) + z.*sin(B0*pi/180)) /...
    (RSUN_REF/CDELT1/ASZ)).*180/pi;
phi_HG = PHI0 + atan(coordxc./ (z.*cos(B0*pi/180) - ...
    coordyc.*sin(B0*pi/180))).*180/pi;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% from heliographic to Stonyhurst heliographic 
theta = theta_HG; %- B0;
phi = phi_HG; %- PHI0;
else
    theta = 0;
    phi = 0;
end
end

function [S,gama,x_scale,y_scale] = proj_parallelogramm(a, theta, phi)
%%%%%%%%%%%% 
% vuketebt project effect-is moxsnas. M1 da M2 aris paralelogramis
% diagonalebi
%%% input
% a = 1; % unit (length of pixel side -- pixel, km, m or sth alse)
% theta = latitude (gradus -- Heliographics Stonyhurst)
% phi   = longitude (gradus -- Heliographics Stonyhurst)
%%% output
% S -- shesabamisi pixelis fartobi 'a' erteulebshi;
% gama -- paralelogramis diagonalebs shoris kutxe radianebshi;
% x_scale -- shesabamisi pixelis x sigrdze deprojectionis shemdeg;
% y_scale -- shesabamisi pixelis y sigrdze deprojectionis shemdeg;
%%%%%%%%%%%% M1 da M2 -- aranairad ar icvleba 
% if theta > 0
%     fprintf('Coordinate locates in North Hemisphere \n ')
%     M1 = (a/cos(theta*pi/180))*...
%         sqrt(cos(2*theta*pi/180)+1+...
%         (sin(theta*pi/180)-tan(phi*pi/180))^2) 
%     
%     M2 = (a/cos(theta*pi/180))*...
%         sqrt(cos(2*theta*pi/180)+1+...
%         (sin(theta*pi/180)+tan(phi*pi/180))^2)
% else
%      fprintf('Coordinate locates in Sourth Hemisphere \n ')
%      M1 = (a/cos(theta*pi/180))*...
%         sqrt(cos(2*theta*pi/180)+1+...
%         (sin(theta*pi/180)+tan(phi*pi/180))^2)
%     
%      M2 = (a/cos(theta*pi/180))*...
%         sqrt(cos(2*theta*pi/180)+1+...
%         (sin(theta*pi/180)-tan(phi*pi/180))^2)  
% end
if (theta ~= 0 || phi ~= 0)
     M1 = (a ./ cos(theta.*pi/180)) .*...
        sqrt(cos(2.*theta.*pi/180) + 1 +...
        (sin(theta.*pi/180) + tan(phi.*pi/180)).^2);
    
     M2 = (a ./ cos(theta.*pi/180)) .*...
        sqrt(cos(2.*theta.*pi/180) + 1 +...
        (sin(theta.*pi/180) - tan(phi.*pi/180)).^2); 
%%% gama kutxe
gama = acos((M1.^2 + M2.^2 - 4*a^2) ./ (2.*M1.*M2));
% gamma = gama*180/pi;
x_scale = a ./ cos(phi.*pi/180);
y_scale = a ./ cos(theta.*pi/180);
S = (M1 .* M2 .* sin(gama)) ./ 2;  %%% area


else
    gama = 0;
    x_scale = 0;
    y_scale = 0;
    S = 0;
end
end
