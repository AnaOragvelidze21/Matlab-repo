function [S_dep_r,dS_dep_r,b_dep_r,db_dep_r,b_val_dep_r,db_val_dep_r] = ...
    Cveni_depr_rad(im,threshold,R,CRPIX1,CRPIX2)
% -----------------------
% unda gamovtvalod S da dS -tvis monacembi deprojectionit
% erteulia unitia megametrebshi, uncert unitia uganzomilebo
% % deprojected area 
% S(yi,xi) = (M1*M2*singama)/2;
% % uncertaned deprojected area
% dS(yi,xi) = (dM1*M2*singama + M1*dM2*singama + M1*M2*dsingama)/2;           
% ---------------------------------------

% constants
R0 = 695.508*10^3; % centimeters
dR0= 0.026*10^3;
dR = 2;
% ---------------------------------------
s = abs(im);          % moduli, s=|s|
sz = size(im);
s1 = zeros(sz);
b_dep_r = zeros(sz);
db_dep_r=zeros(sz);
b1 = zeros(sz);
b_val_dep_r = zeros(sz);
db_val_dep_r= zeros(sz);
b_ind = zeros(sz);
x=zeros(sz);
y=zeros(sz);
sina=zeros(sz);
cosa=zeros(sz);
ctest_depr_r=zeros(sz);
S_dep_r  = zeros(size(im));
dS_dep_r = zeros(size(im));
% ---------------------------------------
for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
         
      sina(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R;
        cosa(i,j)=sqrt(1-(sina(i,j))^2);
        ctest_depr_r(i,j)=(cosa(i,j))^2+(sina(i,j))^2;
        if s(i,j)/cosa(i,j) > threshold
            b_dep_r(i,j) = s(i,j);
             db_dep_r(i,j)=10;
            b1(i,j) = s1(i,j);
            b_val_dep_r(i,j) = im(i,j);
            db_val_dep_r(i,j)=10;
            b_ind(i,j) = 1;
%             b_sindradial(yi,xi)=im(yi,xi);
%             b_unsradial(yi,xi)=s(yi,xi);

% ----------------------------
sinP = (x(i,j)-CRPIX1)/R;       % sine phi
sinT = (y(i,j)-CRPIX2)/R;       % sine theta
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
M1 = (R0/R) * sqrt(2+ttc1^2);
M2 = (R0/R) * sqrt(2+ttc2^2);
% ----------------------------
dM1 = M1 * ((dR0/R0-dR/R) + ((dtanT+dtanP/cosT)*ttc1)/(2+ttc1^2));
dM2 = M2 * ((dR0/R0-dR/R) + ((dtanT-dtanP/cosT)*ttc2)/(2+ttc2^2));
% ----------------------------
%  gama
cosgama  = (M1.^2 + M2.^2 - 4*(R0/R)^2)./(2.*M1.*M2);
singama = sqrt(1-cosgama^2);
% ----------------------------
dcosgama = (R0/R)^2 * (4/(M1*M2)) * (dR/R-dR0/R0)+...
    ((M1^2-M2^2+4*(R0/R)^2)/(2*M1*M2))*(dM1/M1) +...
    ((-M1^2+M2^2+4*(R0/R)^2)/(2*M1*M2))*(dM2/M2);
dsingama = -(cosgama/singama) * dcosgama;
% ----------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% deprojected area 
S_dep_r(i,j) = (M1*M2*singama)/2;
% uncertaned deprojected area
dS_dep_r(i,j) = (dM1*M2*singama + M1*dM2*singama + M1*M2*dsingama)/2;
        else
         S_dep_r(i,j) = 0;
         dS_dep_r(i,j) = 0;
        end
        
    end
end

end


