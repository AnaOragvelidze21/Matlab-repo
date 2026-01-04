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
gama = acos((M1.^2 + M2.^2 - 4.*a.^2) ./ (2.*M1.*M2));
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
