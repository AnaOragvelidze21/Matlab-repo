function [Adc,dAdc,b_SPOCA,db_SPOCA,b_val_SPOCA,db_val_SPOCA,sina,cosa,ctest_dep] = SPOCA_depr_11(im,threshold,R,...
    CRPIX1,CRPIX2)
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
db_SPOCA = zeros(sz);
b1_SPOCA = zeros(sz);
b_val_SPOCA = zeros(sz);
db_val_SPOCA = zeros(sz);
b_ind = zeros(sz);
sina= zeros(sz);
cosa= zeros(sz);
% b_unsradial=zeros(sz);
% b_sindradial=zeros(sz);
ctest_dep=zeros(size(im));
Adc  = zeros(size(im));
dAdc = zeros(size(im));
for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        
      sina(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R;
        cosa(i,j)=sqrt(1-(sina(i,j))^2);
        ctest_dep(i,j)=(cosa(i,j))^2+(sina(i,j))^2;
        if s(i,j) > threshold
            b_SPOCA(i,j) = s(i,j);
           db_SPOCA(i,j)=10;
            b1_SPOCA(i,j) = s1(i,j);
            b_val_SPOCA(i,j) = im(i,j);
            db_val_SPOCA(i,j)=10;
            b_ind(i,j) = 1;
            A = R^2-(x(i,j)-CRPIX1)^2-(y(i,j)-CRPIX2)^2;
            Adc(i,j) = (R0/R)^2 * (R/sqrt(A));
            dAdc(i,j) = (R0^2/R) *...
     (abs(x(i,j)-CRPIX1) + abs(y(i,j)-CRPIX2) + 2*(dR0/R0)*A + (dR/R)*A) / (A^1.5);
        else 
            Adc(i,j)  = 0;
            dAdc(i,j) = 0;
        end
    end
end
% -----------------------
end



