
function [b, b_val, b_ind]=magvelitreshold(image,magnveli)
% shemavali parametrebia: image aris amochrili surati, magnveli aris
% magnituri veli razec meti unda iyos. (threshold)
% gamomavali parametrebia: b_shi aris im elementebis simravle sadac
% magnvelze nakleb piqselebshi gvaqvs nuli, magnvelze meti piqselebis
% adgilas aris images absolituri mnishvneloba(dadebiTi ricxvebi)
% b_val sadac magnvelze naklebia tovebs 0-s sadac metia magnvelze wers
% images mnishvnelobebs
% b_ind aris binaluri surati anu 0-it da 1-ebit shemdgari


s = abs(image);  % moduli
b = zeros(size(image)); % nulovani matrica
b_val = zeros(size(image));  %nulovani matrica
b_ind = zeros(size(image));  %nulovani matrica

for i=1:size(s,1)
    for j=1:size(s,2)
       
        if s(i,j) > magnveli   % raze meti unda iyoooos
            b(i,j) = s(i,j); 
            b_val(i,j) = image(i,j);
            b_ind(i,j) = 1;
        end 
    end
end