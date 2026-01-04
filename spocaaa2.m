clear all
clc

po = 'E:\dam11476\';
t1 = dir('E:\dam11476\*.mat');
load([ po t1.name]);
 
R=RSUN_OBS/CDELT1;  %R0 pixelebshi
a=RSUN_REF/1000;  % R kilometrebshi
w=a/425; %R pixelebshi
r=w/R;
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
        delta(i,j)=asind(sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R);  %alpha kutxe
          cosa(i,j)=acosd(sqrt(1-(sind(delta(i,j)).^2)));
         s1(i,j) = s(i,j) ./cosd((cosa(i,j)));
         if s1(i,j) > m  *(1-sqrt(1-(cosd(cosa(i,j)))^2)/sqrt(2)) % raze meti unda iyoooos
            b(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val(i,j) = im(i,j);
            b_ind(i,j) = 1;
             S(i,j)=r^2.*sum(R./(sqrt(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)));
        end
          
    
    end
end
 
    S1=sum(sum(S))     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
