clear all
clc
global CRPIX1 CRPIX2 CDELT1  RSUN_REF RSUN_OBS 

po = 'E:\sun\';
t1 = dir('E:\sun\*.mat');
load([ po t1.name]);

 
R0=RSUN_OBS/CDELT1;  %R0 pixelebshi
R=RSUN_REF/1000;  % R kilometrebshi
w=R/425; %R pixelebshi
r=w/R0;
 m=700;
 



s = abs(im);
s1 = zeros(size(im));
b = zeros(size(im));
b1 = zeros(size(im));
b_val = zeros(size(im));
b_ind = zeros(size(im));
x = zeros(size(im));
y = zeros(size(im));

for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        sina(i,j)=sqrt(x(i,j).^2+y(i,j).^2)./R; %alpha kutxe
          cosa(i,j)=sqrt(1-(sina(i,j))^2);
         s1(i,j) = s(i,j); %./cosd((cosa(i,j)));
         if s(i,j) > m*(1-sina(i,j)/sqrt(2))   % raze meti unda iyoooos
            b(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val(i,j) = im(i,j);
            b_ind(i,j) = 1;
             b_unsradial(i,j)=s(i,j)*(1-sina(i,j)/sqrt(2));
             S(i,j)=r^2.*sum(R0./(sqrt(R0^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)));
        end
            
    
    end
end
 
       S1=sum(sum(S)) 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
