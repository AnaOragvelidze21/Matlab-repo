function [CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,RSUN_OBS,B0,LON_MIN] =...
    glob_cvladebi(in)
%%%%%%%%%%%%%
% in = readinfo('@.fits')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% global CRPIX1 CRPIX2 CRVAL1 CRVAL2 CDELT1 CDELT2...
%     DSUN_REF RSUN_REF B0
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ASZ = 727000;  % arcsec size in meters
% PHI0 = 0;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
a = find(strcmp(in.PrimaryData.Keywords(:,1),'CRLT_OBS'));
    if a
        B0 = cell2mat(in.PrimaryData.Keywords(a,2));
    else
        disp('Something is wrong with CRLT_OBS')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
b = find(strcmp(in.PrimaryData.Keywords(:,1),'CRPIX1'));
    if b
        CRPIX1 = cell2mat(in.PrimaryData.Keywords(b,2));
    else
        disp('Something is wrong with CRPIX1')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
c = find(strcmp(in.PrimaryData.Keywords(:,1),'CRPIX2'));
    if c
        CRPIX2 = cell2mat(in.PrimaryData.Keywords(c,2));
    else
        disp('Something is wrong with CRPIX2')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
d = find(strcmp(in.PrimaryData.Keywords(:,1),'CRVAL1'));
    if d
        CRVAL1 = cell2mat(in.PrimaryData.Keywords(d,2));
    else
        disp('Something is wrong with CRVAL1')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
e = find(strcmp(in.PrimaryData.Keywords(:,1),'CRVAL2'));
    if e
        CRVAL2 = cell2mat(in.PrimaryData.Keywords(e,2));
    else
        disp('Something is wrong with CRVAL2')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
f = find(strcmp(in.PrimaryData.Keywords(:,1),'CDELT1'));
    if f
        CDELT1 = cell2mat(in.PrimaryData.Keywords(f,2));
    else
        disp('Something is wrong with CDELT1')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
g = find(strcmp(in.PrimaryData.Keywords(:,1),'CDELT2'));
    if g
        CDELT2 = cell2mat(in.PrimaryData.Keywords(g,2));
    else
        disp('Something is wrong with CDELT2')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
h = find(strcmp(in.PrimaryData.Keywords(:,1),'DSUN_REF'));
    if h
        DSUN_REF = cell2mat(in.PrimaryData.Keywords(h,2));
    else
        disp('Something is wrong with DSUN_REF')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
i = find(strcmp(in.PrimaryData.Keywords(:,1),'RSUN_REF'));
    if i
        RSUN_REF = cell2mat(in.PrimaryData.Keywords(i,2));
    else
        disp('Something is wrong with RSUN_REF')
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
j = find(strcmp(in.PrimaryData.Keywords(:,1),'RSUN_OBS'));
    if j
        RSUN_OBS = cell2mat(in.PrimaryData.Keywords(j,2));
    else
        disp('Something is wrong with RSUN_OBS')
    end
    k = find(strcmp(in.PrimaryData.Keywords(:,1),'LON_MIN'));
    if k
        LON_MIN = cell2mat(in.PrimaryData.Keywords(k,2));
    else
        disp('Something is wrong with LON_MIN')
    end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  end
