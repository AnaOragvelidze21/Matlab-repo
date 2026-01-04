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
