function [area, unc_area] = uncertA(imtliani,BWW)

% erteulovani matricit shegvidzlia vipovot fartobi
% imtliani aris binaruli monacemebi AR-is, 
% sadac 1-ia iq aqtiuri area, sadac 0-ia iq araa area.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[row,col] = find(imtliani);
N = size(imtliani,1)*size(imtliani,2);
ind = find(imtliani);
N1 = length(ind);
%------------------------------------------
%'C:\Users\Ilia UN\Dropbox\gulsuni\manuscript2\revision_5\00935844.pdf'
theta = N1/N; %(2.8) % tic

for i = 1:size(imtliani,1)       %y-ia
    for j = 1:size(imtliani,2)   %x-ia
        g = imtliani(i,j);
        p_ot = (1/sqrt(2*pi)) * exp((g-1)^2/2); %(2.9)
        p_bt = (1/sqrt(2*pi)) * exp((g)^2/2);   %(2.10)
        p_t  = theta*p_ot + (1-theta)*p_bt;     %(2.11)
        if imtliani(i,j)
            
            H_t(i,j) = -(theta*p_ot/p_t) * log10(theta*p_ot/p_t) -...
            ((1-theta)*p_bt/p_t) * log10((1-theta)*p_bt/p_t); %(2.12)
            unc(i,j)=H_t(i,j)*BWW(i,j);
        
        else
            unc(i,j)=0;
        end
        
    end
end
% toc
%------------------------------------------
area  = sum(sum(imtliani));
unc_area=sqrt(sum(sum(unc.^2)));
% for i = 1:N1
%     k(i) = H_t(row(i),col(i));
% end
% unc_area = sqrt(sum(k.^2));

% area  = sum(sum(imtliani));
% [row,col] = find(imtliani);
% for i = 1:N1
%     k(i) = H_t(row(i),col(i));
% end
% unc_area = sqrt(sum(k.^2));
%------------------------------------------
% sum1=0
% for i=1:length(row)
%     for j=1:length(col)
%         sum1=sum1+H_t(row(i),col(j));
%     end
% end



end