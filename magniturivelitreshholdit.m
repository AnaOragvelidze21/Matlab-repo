 clc
clear all


t = dir('D:\IDL_Work\Temp\*.fits');
po = 'D:\IDL_Work\Temp\';

magnveli=100;
a=1;
p=1;

global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2  DSUN_REF RSUN_REF B0 PHI0 ASZ
  

for k=1:length(t)   
      image=fitsread([po t(k).name]);
      in = fitsinfo([po t(k).name]);
      [CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,DSUN_REF,RSUN_REF,B0,...
    PHI0,ASZ] = glob_cvladebi(in);

       n=size(image);
      
%       [b, b_val, b_ind]=magvelitreshold(im,magnveli);


[im,b,b1,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
    mtliani(image,magnveli,a,p);
       bjami(k)=sum(sum(b))/(n(1)*n(2));
        b_valjami(k)=sum(sum(b_val))/(n(1)*n(2));
        nakadi(k)=sum(sum(b_val.*S))/(n(1)*n(2));
        nakadi1(k)=sum(sum(b.*S))/(n(1)*n(2));

end
    
    

 
  
   

    

