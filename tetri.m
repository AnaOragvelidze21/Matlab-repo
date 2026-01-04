function [b_ind, b_val] = tetri(image,magnveli)

% s=abs(image);          % moduli, s=|s|
s=image;

b_val = zeros(size(image));
b_ind = zeros(size(image));
for i=1:size(s,1)
    for j=1:size(s,2)
        if s(i,j) > magnveli   % raze meti unda iyoooos
            b_val(i,j) = s(i,j);
            b_ind(i,j) = 1;
        end
    end
end
%   figure(k),imshow(s), hold on