clear
% clc

%%%%%%%%%%%%%%%%%%%%% fits-is koordinatebi
im = fitsread('D:\damushavebuli monacemebi\HMI20120611_205911_6173.fits');
in = fitsinfo('D:\damushavebuli monacemebi\HMI20120611_205911_6173.fits');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,ASZ,B0,PHI0] = glob_cvladebi(in);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[image,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
    mtliani(im,400,1,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
A = sum(sum(S));
magveli(j)=sum(sum(im))/492500.0;
magnu(j)=abs(sum(sum(im))/492500.0);
fprintf('\n\n\nArea of the AR is equal to %4.4f pixel \n\n\n',A)
