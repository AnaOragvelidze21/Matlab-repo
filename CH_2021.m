clear; clc; 

% a=1;
% p=1;
filter=1;    % es ratoa ase???
% m=80;
spoca_numbers = {'0_CH_0000023171','0_CH_0000023328','0_CH_0000023461','0_CH_0000023578',...
    '0_CH_0000023759','0_CH_0000023325','0_CH_0000023309','0_CH_0000001937','0_CH_0000022894'};

%------------------------------------
sp = 1;    % which CH from line 7
    
spoca_number = char(spoca_numbers(sp));
spoca_name = strcat('SPoCA_v1.',spoca_number,'\');

po4 = strcat('D:\Python_Folder_test-aia\',spoca_name,'HMI\Crop\');
po3 = strcat('D:\Python_Folder_test-aia\',spoca_name,'AIA\fitsprep\');
po2 = strcat('D:\Python_Folder_test-aia\',spoca_name,'AIA\Crop\');
po1=strcat('D:\Python_Folder_test-aia\',spoca_name,'AIA\MAT\');
t1 =dir(strcat (po1,'\*.mat'));
t2 = dir(strcat(po2,'\*.fits'));
t3 = dir(strcat(po3,'\*.fits'));
t4 = dir(strcat(po4,'\*.fits'));

% ------ read limb of fits 
namefile = strcat('limb_','SPoCA_v1.',spoca_number,'.fits');
adresslimb = char(strcat('D:\Python_Folder_test-aia\',spoca_name)) ;
% namefile=strcat(adresslimb,namefile);

Limb = fitsread([adresslimb namefile]);


%% 
 
for i=1%:length(t2)

    load([ po1 t1(i).name]);
    imigi = fitsread([po2 t2(i).name]);
    im = fitsread([po2 t2(i).name]);
    img=fitsread([po3 t3(i).name]);
    
    Rsun=rfits([po3 t3(i).name]);
    Rsun=round(Rsun.r_sun);
    circle=createCirclesMask(img,...
            [round(size(img,1)/2) round(size(img,1)/2)], Rsun);   % Rsun is radius of the solar disk
    
% ----  prep fits minus limb of Sun
    img = img - Limb;    


 R = RSUN_OBS/CDELT1;  % -- R pixelebshi, solar radii in pixels
    
%%%%%%%%%%%--
% ---- es ar vici ristvisaa -------------------------------------------------------------------?
  cost = sqrt(1-((CRPIX1-size(im,2)/2)^2+(CRPIX2-size(im,1)/2)^2)/R^2);
  koef = 1.8-0.99*cost; 
  m = (median(img(circle))*koef);
  Marray(i) = m;   % what is it?? what is preim?? -------------------------------------  ?                                  
     if m<0 
         im = preim; 
         m = Marray(i-1);
     end
  preim = im;

% m = 190;

R0 = RSUN_REF/1000;     % -- R km, solar reference radius about 696000 km
r = R0/R;


I = im;  % ------ image of where is CH
% figure, imshow(I)
 
[im_spoca, b_spoca,b_val_spoca,b_ind_spoca,S_spoca,Uncert_S,ctest]=...
    spocaa1_AIA(im, m,R,R0,CRPIX1,CRPIX2,r);

[S_dep,dS_dep,S_non,dS_non,singama,cosgama,dsingama,dcosgama,M1,M2,dM1,dM2] =...
    Cveni_depr_AIA(im,m,CRPIX1,CRPIX2,R0,R);


% ---- aqedan iwyeba maskis gaketeba, depoeqciebuls adarebs
        mskW = S_dep > 0;
   
    
% -- aq ristvisaa sachiro filter? garedan shemodis tan----------------------???
% -- Do filtering of image
    if filter==1
        mskW = filterRegions(mskW);   % script   is in the folder
    end
% figure, imshow(mskW);


    HMI_S_dep = S_dep .* mskW;
    HMI_S_spoca = S_spoca .* mskW;   % spocas monacemebs ar viyenebt da ristvisaa sachiro? -----?
    HMI_S_non = S_non .* mskW;
    

    S_dep = S_dep .* mskW;
    dS_dep = dS_dep .* mskW;
    S_non = S_non .* mskW;
    dS_non = dS_non .* mskW;
    S_spoca = S_spoca .* mskW;     % igive kitxva, ristvisaa sachirospoca???--------?
    Uncert_S = Uncert_S .* mskW;
    
    
% Do multiply of filtered image on Marrayed image----- or something 
        maskedImageW = (mskW .* I);
%  Do gaussian smoothing
    IblurW = imgaussfilt(maskedImageW,4);
%     figure, imshow(IblurW), hold off
% Do contour on smoothed filtered threshloded image 
figure,
    countourimage = contour(IblurW,'ShowText','on');
    

    
    [x, y, z] = C2xyz(countourimage);
    x = x'; y = y'; %z= num2cell(z)';

%     x_cp = 2048-CRPIX1+size(im,2)/2;
%     y_cp = 2048-CRPIX2+size(im,1)/2;
%     x_c = (x_cp-2048+1) * CDELT1;
%     y_c = (y_cp-2048+1) * CDELT1;
%         format longG
%         shapedata = struct('Geometry', 'PolyLine','X_center', x_c, 'Y_center', y_c, 'X', x, 'Y', y,'shape_value', z);
%         save shapedata shapedata
%   shapewrite(shapedata, 'myfile');

%---> fitsis surats davaxatot poligoni
figure,  imshow(imigi,[0 1000]), 
axis on
hold on

ind = find(z==10)
for ii = 1:ind(end)
    xax = cell2mat(x(ii));
    yax = cell2mat(y(ii));
    plot(xax,yax,'r.-','LineWidth',2),hold on
end

    
%---% --- Save contured smoothed filtered thresholded images in folder images
%     addressImgAIA = strcat('D:\Python_Folder_test-aia\',spoca_name,'AIA\Images\','CH-',num2str(i),'.png');
%     saveas(gcf, addressImgAIA);
    axmaskW = IblurW>5;
    

   
% -- es ras aketebs??? -----------------------------------------------?
    BWW = bwareaopen(axmaskW,10);
    bndrW = bwboundaries(BWW,'noholes');
    N_bndrW = size(bndrW,1);


    format short
% jer-jerobit aramgonia gvchirdebodes
% % without deprojection, calculate area of no deprejocted image
    non_deprojection(i) = sum(sum(S_non))
%     unc_non_deprojection(i) = sum(sum(dS_non));
%     
% %Cveni_depr_AIA Area and uncertainity     
% 	unc_S_dep1(i) =  sum(sum(dS_dep));
	S_dep1(i) = sum(sum(S_dep))
% 
% %spoca Area and uncertainity
%     area_spoca1(i) = sum(sum(S_spoca));
%     unc_area_spoca1(i) = sum(sum(Uncert_S));
    
    
% %HMI &&&&&&&&&&&&&&&&&&&&7 
% HMI=fitsread([po4 t4(i).name]);
% HMI_IM=(HMI.*(mskW));
% 
% %calculate signed and unsigned magnetic flux
%     signed(i)=sum(sum(HMI_IM));
%     unsigned(i)=sum(sum(abs(HMI_IM)));
%     
%     flux_signed(i)=sum(sum(10^10*S_dep.*HMI_IM));
% %     flux_signed_unc(i)=sum(sum(10.*S_dep+signed.*dS_dep));
%     flux_unsigned(i)=sum(sum(10^10*S_dep.*abs(HMI_IM)));
% 
% 
%     flux_signed_spoca(i)=sum(sum(10^10*S_spoca.*HMI_IM)); 
%     flux_unsigned_spoca(i)=sum(sum(10^10*S_spoca.*abs(HMI_IM)));
% %     flux_unsigned_spoca_unc(i)=sum(sum((10*SPOCA_S)+(b_SPOCA.*SPOCA_dS)));
%     
%     flux_signed_non(i)=sum(sum(10^10*S_non.*HMI_IM));
%     flux_unsigned_non(i)=sum(sum(10^10*S_non.*abs(HMI_IM)));
%       
%     
%     addressHMI=strcat('D:\Python_Folder_test-aia\',spoca_name,'HMI\MAT\','HMI-',num2str(i),'.mat');
%     addressImg=strcat('D:\Python_Folder_test-aia\',spoca_name,'HMI\Images\','CH-',num2str(i),'.mat');
%     addressImgAIA=strcat('D:\Python_Folder_test-aia\',spoca_name,'AIA\Images\','CH-',num2str(i),'.png');
% 
% %     save(addressHMI,'HMI_IM') ;  
% %     save(addressImg,...
% %          'HMI_S_dep','HMI_S_spoca','HMI_S_non','singama','cosgama','dsingama','dcosgama','M1','M2','dM1','dM2') ;
    
end
  
  
 
% if filter==1
%     address=strcat('D:\Python_Folder_test-aia\',spoca_name,spoca_name(1:length(spoca_name)-1),'_filtered.mat');
% else
%     address=strcat('D:\Python_Folder_test-aia\',spoca_name,spoca_name(1:length(spoca_name)-1),'.mat');   
% end
% 
% save(address,'maskedImageW','Uncert_S','dS_dep','dS_non','S_dep','S_dep1','area_spoca1','S_spoca','S_non',...
%       'unc_area_spoca1','non_deprojection','unc_non_deprojection',...
%       'signed','unsigned','flux_signed','flux_unsigned','flux_signed_spoca','flux_unsigned_spoca',...
%       'flux_signed_non','flux_unsigned_non');




% coord1=linspace(coord(1)-164,coord(length(coord))+164,length(Area_km1));
% figure
% plot(S_dep_smoothed)
% % axis([coord1(1) coord1(length(coord1)-1) 0 2*10^10])
% hold on
% plot(area_spoca_smoothed)
% 
% plot(non_deprojection_smoothed)
% 
% plot(S_dep1)
% legend('Area-1','Area-spoca')
% 
% 
% title(spoca_name(1:length(spoca_name)-1),'Interpreter','none')
% hold off

%  axis([long(1) long(length(long)) 0 5*10^9])
 
% saveas(figure,strcat('D:\Python_Folder_test-aia\',spoca_name,spoca_name(1:length(spoca_name)-1),'.png')) 



% sp=open(address)


