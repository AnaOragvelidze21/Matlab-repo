function [im, b_r, b1_r, b_val_r,b_ind_r,b_unsradial_r,...
    b_sindradial_r,S_r,sina_r,cosa_r,ctest_r,Uncert_S_r,x,y]=spocaa1_r(im, m,R,R0,CRPIX1,CRPIX2,r)
dR = 2;
dR0 = 0.026;
s_r = abs(im);
s1_r = zeros(size(im));
b_r = zeros(size(im));
b1_r = zeros(size(im));
b_val_r = zeros(size(im));
b_ind_r = zeros(size(im));
x = zeros(size(im));
y = zeros(size(im));
S_r = zeros(size(im));
b_unsradial_r= zeros(size(im));
b_sindradial_r=zeros(size(im));
Uncert_S_r=zeros(size(im));

for i=1:size(s_r,1)
    for j=1:size(s_r,2)
        x(i,j) = j;
        y(i,j) = i;
        sina_r(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R; %alpha kutxe
          cosa_r(i,j)=sqrt(1-(sina_r(i,j))^2);
          ctest_r(i,j)=(cosa_r(i,j))^2+(sina_r(i,j))^2;
         s1_r(i,j) = s_r(i,j); %./cosd((cosa(i,j)));
         if s_r(i,j)/cosa_r(i,j) > m  %*(1-sina(i,j))   % raze meti unda iyoooos
            b_r(i,j) = s_r(i,j);
            b1_r(i,j) = s1_r(i,j);
            b_val_r(i,j) = im(i,j);
            b_ind_r(i,j) = 1;
            b_unsradial_r(i,j)=s_r(i,j)/cosa_r(i,j);
            b_sindradial_r(i,j)= b_val_r(i,j)/cosa_r(i,j);
             S_r(i,j)=r^2*R/(sqrt(R^2-(x(i,j)-CRPIX1)^2-(y(i,j)-CRPIX2)^2));
             
 Uncert_S_r(i,j)=(R0^2/R)*(abs(x(i,j)-CRPIX1)+abs(y(i,j)-CRPIX2)...
                           +2*(dR0/R0)*(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)...
                           +dR/R*(2*R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2))...
                           /(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)^1.5;
        end
            
    
    end
end
 
     
