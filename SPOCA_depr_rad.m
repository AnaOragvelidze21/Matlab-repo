function [Adc,dAdc,b_SPOCA,b_val_SPOCA] = SPOCA_depr_rad(im,threshold,xc,yc,R)
% -----------------------
% SPOCA fartobis itvis aset nairad, 
% erteulia unitia megametrebshi, uncert unitia uganzomilebo
% unda gamovtvalod S da dS -tvis monacembi deprojectionit
% -----------------------

% constants
R0 = 695.508*10^3; % centimeters 
dR0= 0.026*10^3;
dR = 2;
% -----------------------
s = abs(im);          % moduli, s=|s|
sz = size(im);
s1 = zeros(sz);
b_SPOCA = zeros(sz);
b1_SPOCA = zeros(sz);
b_val_SPOCA = zeros(sz);
b_ind = zeros(sz);
% b_unsradial=zeros(sz);
% b_sindradial=zeros(sz);
Adc  = zeros(size(im));
dAdc = zeros(size(im));
for xi=1:size(im,2)
    for yi=1:size(im,1)
        sina(yi,xi)=sqrt((xi-xc)^2+(yi-yc)^2)/R;
        cosa(yi,xi)=sqrt(1-(sina(yi,xi))^2);
        if s(yi,xi)/cosa(yi,xi) > threshold
            b_SPOCA(yi,xi) = s(yi,xi);
            b1_SPOCA(yi,xi) = s1(yi,xi);
            b_val_SPOCA(yi,xi) = im(yi,xi);
            b_ind(yi,xi) = 1;
            A = R^2-(xi-xc)^2-(yi-yc)^2;
            Adc(yi,xi) = (R0/R)^2 * (R/sqrt(A));
            dAdc(yi,xi) = (R0^2/R) *...
     (abs(xi-xc) + abs(yi-yc) + 2*(dR0/R0)*A + (dR/R)*A) / (A^1.5);
        else 
            Adc(yi,xi)  = 0;
            dAdc(yi,xi) = 0;
        end
    end
end
% -----------------------
end