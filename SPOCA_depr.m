function [Adc,dAdc] = SPOCA_depr(im,threshold,xc,yc,R)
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

Adc  = zeros(size(im));
dAdc = zeros(size(im));
for xi=1:size(im,2)
    for yi=1:size(im,1)
        if im(yi,xi) > threshold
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