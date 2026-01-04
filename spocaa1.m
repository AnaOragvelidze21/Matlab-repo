function [im, b_spoca,b_val_spoca,b_ind_spoca,S_spoca,ctest]=spocaa1(im, m,R,CRPIX1,CRPIX2,r)

 
dR = 2;
dR0 = 0.026;
s = abs(im);
s1 = zeros(size(im));
b_spoca= zeros(size(im));
b1 = zeros(size(im));
b_val_spoca = zeros(size(im));
b_ind_spoca = zeros(size(im));
x = zeros(size(im));
y = zeros(size(im));
S_spoca = zeros(size(im));


for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        sina(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R; %alpha kutxe
          cosa(i,j)=sqrt(1-(sina(i,j))^2);
          ctest(i,j)=(cosa(i,j))^2+(sina(i,j))^2;
         s1(i,j) = s(i,j); %./cosd((cosa(i,j)));
         if s(i,j) > m  %*(1-sina(i,j))   % raze meti unda iyoooos
            b_spoca(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val_spoca(i,j) = im(i,j);
            b_ind_spoca(i,j) = 1;
%              b_unsradial(i,j)=s(i,j)*(1-sina(i,j)/sqrt(2));
             S_spoca(i,j)=r^2*R/(sqrt(R^2-(x(i,j)-CRPIX1)^2-(y(i,j)-CRPIX2)^2));
             
%              Uncert_S(i,j)=(R0^2/R)*(abs(x(i,j)-CRPIX1)+abs(y(i,j)-CRPIX2)...
%                            +2*(dR0/R0)*(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)...
%                            +dR/R*(2*R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2))...
%                            /(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)^1.5;
        end
            
    
    end
end
 
     
