clc
clear all


t = dir('D:\prepi\*.fits');
po = 'D:\prepi\';
t1 = dir('D:\header\*.sav');
po2 = 'D:\header\';
magnveli=50;
a=1;
p=1;
  global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2...
    DSUN_REF RSUN_REF B0

for k=1:length(t)   
      image=fitsread([po t(k).name]);
      in = restore_idl([po2 t1(k).name]);
      B0=double(in.P1); 
      CRPIX1=double(in.P2);
      CRPIX2=double(in.P3); 
      CRVAL1=double(in.P4);
      CRVAL2=double(in.P5); 
      CDELT1=double(in.P6); 
      CDELT2=double(in.P7); 
      DSUN_REF=double(in.P8);
      RSUN_REF=double(in.P9); 

       n=size(image);
      


 [im,b,b1,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
     mtliani(image,magnveli,a,p);
       bjami(k)=sum(sum(b))/(n(1)*n(2));
        b_valjami(k)=sum(sum(b_val))/(n(1)*n(2));
        nakadi(k)=sum(sum(b_val.*S))/(n(1)*n(2));
        nakadi1(k)=sum(sum(b.*S))/(n(1)*n(2));

end
    
    

 
  
   

    

