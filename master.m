clear
% clc

%%%%%%%%%%%%%%%%%%%%% fits-is koordinatebi
im = fitsread('D:\mag\hmi_m_45s_2014_04_30_17_02_15_tai_magnetogram.fits');
in = fitsinfo('D:\mag\hmi_m_45s_2014_04_30_17_02_15_tai_magnetogram.fits');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,ASZ,B0,PHI0] = glob_cvladebi(in);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[image,b_val,b_ind,x,y,phi,theta,S,gama,x_scale,y_scale] =...
    mtliani(im,400,1,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
A = sum(sum(S));
fprintf('\n\n\nArea of the AR is equal to %4.4f pixel \n\n\n',A)
