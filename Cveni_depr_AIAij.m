function [S,dS,S_non,dS_non,singama,cosgama,dsingama,dcosgama,M1,M2,dM1,dM2] = Cveni_depr_AIAij(im,threshold,xc,yc,R0,R)
% -----------------------
% unda gamovtvalod S da dS -tvis monacembi deprojectionit
% erteulia unitia megametrebshi, uncert unitia uganzomilebo
% % deprojected area 
% S(yi,xi) = (M1*M2*singama)/2;
% % uncertaned deprojected area
% dS(yi,xi) = (dM1*M2*singama + M1*dM2*singama + M1*M2*dsingama)/2;           
% ---------------------------------------

% constants
%R0 = 695.508*10^3; % kilometers
dR0= 0.026*10^3;
dR = 2;


S  = zeros(size(im));
dS = zeros(size(im));
% ---------------------------------------
for xi=1:size(im,2)
    for yi=1:size(im,1)
        if im(yi,xi) < threshold && sqrt((xi-xc)^2+(yi-yc)^2)<=R

% ----------------------------
sinP = (xi-xc)/R;       % sine phi
sinT = (yi-yc)/R;       % sine theta
cosP = sqrt(1-sinP^2);  % cosine phi
cosT = sqrt(1-sinT^2); 	% cosine theta
tanP = sinP/cosP;       % tangent phi
tanT = sinT/cosT;       % tangent theta
% ----------------------------
dsinP = (1/R) * (1-sinP * dR);
dsinT = (1/R) * (1-sinT * dR);
% ----------------------------
dcosP = -(sinP/cosP) * dsinP;
dcosT = -(sinT/cosT) * dsinT;
% ----------------------------
dtanP = -(1/(cosP^2*sinP))*dcosP;
dtanT = -(1/(cosT^2*sinT))*dcosT;
% ----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% M1 da M2
ttc1 = tanT+tanP/cosT;
ttc2 = tanT-tanP/cosT;
M1(yi,xi) = (R0/R) * sqrt(2+ttc1^2);
M2(yi,xi)= (R0/R) * sqrt(2+ttc2^2);
% ----------------------------
dM1 = M1 * ((dR0/R0-dR/R) + ((dtanT+dtanP/cosT)*ttc1)/(2+ttc1^2));
dM2 = M2 * ((dR0/R0-dR/R) + ((dtanT-dtanP/cosT)*ttc2)/(2+ttc2^2));
% ----------------------------
%  gama
cosgama(yi,xi)  = (M1(yi,xi).^2 + M2(yi,xi).^2 - 4*(R0/R)^2)./(2.*M1(yi,xi).*M2(yi,xi));
singama (yi,xi)= sqrt(1-cosgama(yi,xi).^2);
% ----------------------------
dcosgama(yi,xi) = (R0./R)^2. * (4./(M1(yi,xi).*M2(yi,xi))) .* (dR./R-dR0./R0)+...
    ((M1(yi,xi).^2-M2(yi,xi).^2+4*(R0/R)^2)/(2*M1(yi,xi).*M2(yi,xi))).*(dM1(yi,xi)./M1(yi,xi)) +...
    ((-M1(yi,xi).^2+M2(yi,xi).^2+4.*(R0/R)^2)/(2.*M1(yi,xi).*M2(yi,xi))).*(dM2(yi,xi)./M2(yi,xi));
dsingama(yi,xi) = -(cosgama(yi,xi)/singama(yi,xi)) * dcosgama(yi,xi);
% ----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% deprojected area 
S(yi,xi) = (M1(yi,xi).*M2(yi,xi).*singama(yi,xi))/2;
% non deprojected area
S_non(yi,xi)=(R0/R)^2;
dS_non(yi,xi)=2*(R0/R)^2*(dR0/R0-dR/R);
% uncertaned deprojected area
dS(yi,xi) = (dM1(yi,xi).*M2(yi,xi).*singama(yi,xi) + M1(yi,xi).*dM2(yi,xi).*singama(yi,xi) + M1(yi,xi).*M2(yi,xi).*dsingama(yi,xi))/2;
        else
         S(yi,xi) = 0;
         dS(yi,xi) = 0;
         S_non(yi,xi)=0;
         dS_non(yi,xi)=0;
        end
        
    end
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%% coordinates
