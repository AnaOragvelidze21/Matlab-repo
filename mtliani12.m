function [im,x,y,phi,theta,S,gama,x_scale,y_scale] =...
    mtliani12(im,a,p,CRPIX1, CRPIX2, CRVAL1,...
            CRVAL2, CDELT1, CDELT2,DSUN_REF, RSUN_REF, B0)
%%%%%%%%%%%% 
%%% input
% image -- surati FITS file-dan. amochrili an ...;
% magnveli -- magnituri veli threshold, raze meti unda vnaxot;
% a -- argumenti, unit (length of pixel side -- pixel, km, m or sth alse);
% p -- tu 0-ia mashin phi da theta iwereba 0, anu projections ar aketebs
% tu arada mashin projections aketebs.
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
s = abs(im);          % moduli, s=|s|
% s = image;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% s1 = zeros(size(im));
x = zeros(size(im));
y = zeros(size(im));
phi = zeros(size(im));
theta = zeros(size(im));
S = zeros(size(im));
gama = zeros(size(im));
x_scale = zeros(size(im));
y_scale = zeros(size(im));
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        [phi(i,j), theta(i,j)] = angles(x(i,j),y(i,j), CRPIX1, CRPIX2, CRVAL1,...
            CRVAL2, CDELT1, CDELT2,DSUN_REF, RSUN_REF, B0);
%         s1(i,j) = s(i,j) ./ (cos(phi(i,j).*pi/180).*cos(theta(i,j).*pi/180));
%         if s1(i,j) > magnveli   % raze meti unda iyoooos
%             b(i,j) = s(i,j);
%             b1(i,j) = s1(i,j);
%             b_val(i,j) = image(i,j);
%             b_ind(i,j) = 1;
            if p 
                [S(i,j),gama(i,j),x_scale(i,j),y_scale(i,j)] =...
                proj_parallelogram(a, theta(i,j), phi(i,j));
            else
                [S(i,j),gama(i,j),x_scale(i,j),y_scale(i,j)] =...
                proj_parallelogram(a, 0, 0);
            end
        
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end

function [phi, theta] = angles(x,y, CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1, CDELT2,...
    DSUN_REF, RSUN_REF, B0)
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
coordx = -((x - CRPIX1) .* CDELT1 + CRVAL1);  % arcsec --> phi   
coordy = ((y - CRPIX2) .* CDELT2 + CRVAL2);   % arcsec --> theta
coordxt = coordx./3600; % gradusi
coordyt = coordy./3600; % gradusi
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
d1= sqrt((RSUN_REF/CDELT1/ASZ)^2 - coordx.^2 - coordy.^2);  % arcsec
d2= DSUN_REF/CDELT1/ASZ - d1;  % arcsec
d = sqrt(d2.^2 + coordx.^2 + coordy.^2);  % arcsec
coordxc = d.* cos(coordyt.*pi/180) .* sin(coordxt.*pi/180);
coordyc = d.* sin(coordyt.*pi/180);
z = sqrt((RSUN_REF/CDELT1/ASZ)^2 - coordxc.^2 -coordyc.^2);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
theta_HG = asin((coordyc.* cos(B0*pi/180) + z.*sin(B0*pi/180)) /...
    (RSUN_REF/CDELT1/ASZ)).*180/pi;
phi_HG = PHI0 + atan(coordxc./ (z.*cos(B0*pi/180) - ...
    coordyc.*sin(B0*pi/180))).*180/pi;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
theta = theta_HG - B0;
phi = phi_HG - PHI0;
end

function [S,gama,x_scale,y_scale] = proj_parallelogram(a, theta, phi)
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
     M1 = (a ./ cos(theta.*pi/180)) .*...
        sqrt(cos(2.*theta.*pi/180) + 1 +...
        (sin(theta.*pi/180) + tan(phi.*pi/180)).^2);
    
     M2 = (a ./ cos(theta.*pi/180)) .*...
        sqrt(cos(2.*theta.*pi/180) + 1 +...
        (sin(theta.*pi/180) - tan(phi.*pi/180)).^2); 
%%% gama kutxe
gama  = acos((M1.^2 + M2.^2 - 4*a^2) ./ (2.*M1.*M2));
% gamma = gama*180/pi;
x_scale = a ./ cos(phi.*pi/180);
y_scale = a ./ cos(theta.*pi/180);
S = (M1 .* M2 .* sin(gama)) ./ 2;  %%% area
end
