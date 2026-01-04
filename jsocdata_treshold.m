function [image,b,b1,b_val,b_ind,S] =...
    jsocdata_treshold(image,m)
%%% input
% image -- surati FITS file-dan. amochrili an ...;
% magnveli -- magnituri veli threshold, raze meti unda vnaxot;
% a -- argumenti, unit (length of pixel side -- pixel, km, m or sth alse);
% p -- tu 0-ia mashin phi da theta aris 0, anu projections ar aketebs
% tu p=1 mashin gvaqvs phi da theta da projections aketebs. sxva
% shemtxvevebi ar gvaqvs, anu p unda iyos 0 an 1;
%%% output
% image -- surati, romelic shedgeba 1 da 0. 1 iq sadac image > magnveli, 0
% danarchen adgilas; 
% b_val -- image values which are larger than magnveli;
% b_ind -- surati, romelic shedgeba 1 da 0. 1 iq sadac image > magnveli, 0
% danarchen adgilas;
% x -- FITS-is pixelis koordinati;
% y -- FITS-is pixelis koordinati;
% phi -- heliographic Stonyhurst coordinate;
% theta -- heliographic Stonyhurst coordinate;
% S -- shesabamisi pixelis fartobi 'a' erteulebshi;
% gama -- paralelogramis diagonalebs shoris kutxe radianebshi;
% x_scale -- shesabamisi pixelis x sigrdze deprojectionis shemdeg;
% y_scale -- shesabamisi pixelis y sigrdze deprojectionis shemdeg;
%%%%%%%%%%%%%%%%%%% %%%%%%%%%%%%%%%%%%%
% image surati aris FITS-iad AR amochrili, gadagvyavs absolutur
% mnishvnelobebshi rom yvela pixelis intensivoba iyos dadebiti (s), shemdeg
% vedzebt im koordinatebs sadac value metia magnvelze, da mattvis vedzebt x
% da y, romlisganac vitvlit phi da thetas, da sabolood pixelis fartobs (S)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
s = abs(image);          % moduli, s=|s|
sz = size(image);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
s1 = zeros(sz);
b = zeros(sz);
b1 = zeros(sz);
b_val = zeros(sz);
b_ind = zeros(sz);
x = zeros(sz);
y = zeros(sz);
S = zeros(sz);
b_unsradial=zeros(sz);
b_sindradial=zeros(sz);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:size(s,1)
    for j=1:size(s,2)
        x(i,j) = j;
        y(i,j) = i;
        
       if s(i,j) > m  
            b(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val(i,j) = image(i,j);
            b_ind(i,j) = 1;
            b_sindradial(i,j)=image(i,j);
            b_unsradial(i,j)=s(i,j);   
                
            
        end
    end
end

end

