function [im, b_spoca,b_val_spoca,b_ind_spoca,S_spoca,Uncert_S,ctest] =...
                            spocaa1_AIA(im, m,R,R0,CRPIX1,CRPIX2,r)

 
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
  if s(i,j) < m  && sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)<=R  %*(1-sina(i,j))   % raze meti unda iyoooos
        sina(i,j)=sqrt((x(i,j)-CRPIX1)^2+(y(i,j)-CRPIX2)^2)/R; %alpha kutxe
          cosa(i,j)=sqrt(1-(sina(i,j))^2);
          ctest(i,j)=(cosa(i,j))^2+(sina(i,j))^2;
         s1(i,j) = s(i,j); %./cosd((cosa(i,j)));
         

            b_spoca(i,j) = s(i,j);
            b1(i,j) = s1(i,j);
            b_val_spoca(i,j) = im(i,j);
            b_ind_spoca(i,j) = 1;
%              b_unsradial(i,j)=s(i,j)*(1-sina(i,j)/sqrt(2));
             S_spoca(i,j)=r^2*R/(sqrt(R^2-(x(i,j)-CRPIX1)^2-(y(i,j)-CRPIX2)^2));
             
             Uncert_S(i,j)=(R0^2/R)*(abs(x(i,j)-CRPIX1)+abs(y(i,j)-CRPIX2)...
                           +2*(dR0/R0)*(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)...
                           +dR/R*(2*R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2))...
                           /(R^2-(x(i,j)-CRPIX1).^2-(y(i,j)-CRPIX2).^2)^1.5;
        else
         S_spoca(i,j) = 0;
         Uncert_S(i,j) = 0;
         
         sina(i,j)=0; %alpha kutxe
          cosa(i,j)=0;
          ctest(i,j)=0;
         s1(i,j) = 0;
         

            b_spoca(i,j) = 0;
            b1(i,j) = 0;
            b_val_spoca(i,j) = 0;
            b_ind_spoca(i,j) = 0;
  end
       end
            
    
    end
end
 
     
