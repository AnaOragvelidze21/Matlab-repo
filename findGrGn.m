function [gr,gn]=findGrGn(coordX,coordY,X0,Y0,solB,R0)
% coordX - x koordinata, coordY - y koordinata, 
% X0,Y0 - diskic centraluri pixselis koordinatebi
% solB - fitsis Sesabamisi ekvatoris centraluri wertilis gadaxra diskis
% centridan gradusebSi, R0 - diskis radiusi piqselebSi
X0m=coordX;
X0m(:)=X0;
Y0m=coordY;
Y0m(:)=Y0;

x = coordX - X0m;
y = -(coordY - Y0m);
bor = (pi / 180) * solB;
r = sqrt((x.^ 2) + (y.^ 2));
sinB = sqrt(1 - (r / R0).^ 2) * sin(bor) + (y .* cos(bor) / R0);
b = (180/pi)*asin(sinB);
sinl = x./(R0*cos(b*pi/180));
onem=r;
onem(:)=1;
if onem - (r / R0)>=0
    gr = (180 / pi) * asin(sinl);
    gn = b;
else
    gr=NaN;
    gn=NaN;
end
end