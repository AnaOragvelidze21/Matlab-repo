 clc
clear all

a=1;
p=0;
m=500;
po = 'D:\AR-11476\magmetogram\';
t1 = dir('D:\AR-11476\magmetogram\*.fits');

for i=1:length(t1)
    image = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);

RSUN_OBS=in.PrimaryData.Keywords{57,2};
DSUN_REF=in.PrimaryData.Keywords{58,2};
RSUN_REF=in.PrimaryData.Keywords{59,2};
CDELT1=in.PrimaryData.Keywords {43,2};
CDELT2=in.PrimaryData.Keywords {44,2};
CRPIX1=in.PrimaryData.Keywords{39,2};
CRPIX2=in.PrimaryData.Keywords{40,2};
CRVAL1=in.PrimaryData.Keywords{41,2};
CRVAL2=in.PrimaryData.Keywords{42,2};
B0=in.PrimaryData.Keywords{61,2};

s = abs(image);          % moduli, s=|s|
sz = size(image);
s1 = zeros(sz);
b = zeros(sz);
b1 = zeros(sz);
b_val = zeros(sz);
b_ind = zeros(sz);

for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        [phi(i,j), theta(i,j)] = anglesm(x(i,j),y(i,j),...
            CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
            DSUN_REF,RSUN_REF,B0);
        s1(i,j) = s(i,j) ./ (cos(phi(i,j).*pi/180).*cos(theta(i,j).*pi/180));
        if s1(i,j) > m && phi(i,j)~=0 && theta(i,j)~=0
            b(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val(i,j) = image(i,j);
            b_ind(i,j) = 1;
        end
    end
end
end



 bjami(i)=sum(sum(b));
 b_valjami(i)=sum(sum(b_val));