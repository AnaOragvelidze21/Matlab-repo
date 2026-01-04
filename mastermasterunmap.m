clc
clear all
a=1;
p=1;
m=0;
areacoef=1;
po = 'D:\AR-11476\unmap\I\';
t1 = dir('D:\AR-11476\unmap\I\*.fits');

for i=1:10 %length(t1)
    disp(i)
    imm = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);
        im=flip(imm,2);
LON_MIN=in.PrimaryData.Keywords{132,2};
LON_MIN_CEA=in.PrimaryData.Keywords{114,2};
[CRPIX1,CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
DSUN_REF,RSUN_REF,RSUN_OBS,B0] =glob_cvladebi(in);
R=RSUN_REF/CDELT1;  %R pixelebshi
R0=RSUN_REF/1000;  % R km
r=R0/R;
k=RSUN_REF/1000;
z=RSUN_OBS/CDELT1;
pixel_km=(RSUN_REF/1000)/(RSUN_OBS/CDELT1);
[image,b,b1,b_val,b_ind,b_unsradial, b_sindradial,sina,cosa,...
 S,s1,gama,x_scale,y_scale, x, y, theta, phi] =...
    mtliani_matcos(im,m,p,R, CRPIX1, CRPIX2,CRVAL1,CRVAL2,CDELT1,CDELT2,...
    DSUN_REF,RSUN_REF,B0,a);
S1(i)=sum(sum(S)); %pixel
Area_dep(i)=S1(i)*(pixel_km)^2;% km^2
Sn=size(S);
Area_undep(i)=sum(sum(b_ind.*(pixel_km)^2));
% Area_jsocdatajami(i)=sum(sum(1.33*1e+5.* b_ind)); 
% [im, b_spoca,b_val_spoca,b_ind_spoca,S_spoca,ctest]=...
%     spocaa1(im, m,R,CRPIX1,CRPIX2,r);
% Area_spoca(i)=sum(sum(S.*pixel_km));

%--------------------------------------
%% 
mS(i)=mean(nonzeros(S));
I = im;
mnI=mean(I(:));
mskB=I<m;
mskW=I>m;
maskedImageB = mskB .* imcomplement(I);
maskedImageW = mskW .* I;


gagluveba=42;
IblurB = imgaussfilt(maskedImageB,gagluveba);
IblurW = imgaussfilt(maskedImageW,gagluveba);

% aq iwyeba maskis keteba
axmaskB=IblurB>100;
axmaskW=IblurW>50;
maxmasB(i)=mean(nonzeros(axmaskB));
maxmasW(i)=mean(nonzeros(axmaskW));
BWB = bwareaopen(axmaskB,10);
BWW = bwareaopen(axmaskW,10);
bndrB=bwboundaries(BWB,'noholes');
N_bndrB=size(bndrB,1);
bndrW=bwboundaries(BWW,'noholes');
N_bndrW=size(bndrW,1);
bndrBW=bwboundaries(BWB.*BWW,'noholes');
N_bndrBW=size(bndrBW,1);


% figrad_B(i)=figure;
% % imshow(I);
% set(gca,'YDir','normal')
% hold on
% if N_bndrB>0
%     for j=1:N_bndrB
%         fB(j)=fill(bndrB{j}(:,2),bndrB{j}(:,1), 'b');
%         set(fB(j),'facealpha',.3)
%     end
% end
% if N_bndrW>0
%     for j=1:N_bndrW
%         fW(j)=fill(bndrW{j}(:,2),bndrW{j}(:,1), 'r');
%         set(fW(j),'facealpha',.3)
%     end
% end
% if N_bndrBW>0
%     for j=1:N_bndrBW
%         fill(bndrBW{j}(:,2),bndrBW{j}(:,1), 'y');
%     end
% end
% axis([0 1050 0 700] )
% title(['LONG' num2str(LON_MIN)]);
% saveas(figrad_B(i),['figurerad_' num2str(i) '.jpg']);
%________________Area_______________________
maskBW=BWB.*BWW;


Area_maskB_CEA(i)=sum(sum(1.33*1e+5.*axmaskB)); %km^2 
Area_maskW_CEA(i)=sum(sum(1.33*1e+5.*axmaskW));  %km^2 
Area_maskBW_CEA(i)=sum(sum(maskBW.*1.33*1e+5));  %km^2 
Area_maskB(i)= sum(sum(axmaskB.*S))*(k/z)^2;   %km^2 
Area_maskW(i)=sum(sum(axmaskW.*S))*(k/z)^2;  %km^2 
Area_maskBW(i)=sum(sum(BWB.*BWW))*(k/z)^2; %km^2   

Total_Area(i)=(Area_maskB(i)+Area_maskW(i))-Area_maskBW(i);
Total_Area_CEA(i)=(Area_maskB_CEA(i)+Area_maskW_CEA(i))-Area_maskBW_CEA(i);

    




% mascxB(i)=sum(sum(Area_maskB.*phi))./ sum(sum(Area_maskB));
% mascxW(i)=sum(sum(Area_maskW.*phi))./ sum(sum(Area_maskW));
% mascyB(i)=sum(sum(Area_maskB.*theta))./ sum(sum(Area_maskB));
% mascyW(i)=sum(sum(Area_maskW.*theta))./ sum(sum(Area_maskW));
% mS_mask(i)=mean(nonzeros(Area_maskB));


%_________or wertils shoris mandzili_________
% mandzili(i)=sqrt((mascxW(i)-mascxB(i)).^2+(mascyW(i)-mascyB(i)).^2);

% [BndrB,~,NboB,~] = bwboundaries(axmaskB,'noholes');
% 
% [BndrW,~,NboW,~] = bwboundaries(axmaskW,'noholes');
% for k=1:NboB
%     if NboB>1
%         if length(BndrB{1,1})>length(BndrB{2,1})
%          n2=1;
%         else n2=2;
%          end
%     else n2=1;
%     end
%     boundary= vertcat(BndrB{:}, BndrW{:});
%      boundary1= vertcat(BndrB{:});
%     xbB=boundary(:,2);
%     ybB=boundary(:,1);
%    
% [grB,gnB]=findGrGn(xbB,ybB,CRPIX1,CRPIX2,B0,R);  
% BndHB{k}=[gnB grB];
% cgrB=mean(grB);
% crnB=mean(gnB);
% grBN=grB-cgrB;
% gnBN=gnB-crnB;
% bor =0;
% first=length(BndrB{1,1});
% 
% x1_cB=(R.*cos(gnBN(1:first).*pi/180).*sin(grBN(1:first).*pi./180));
% y1_cB=(R.*(sin(gnBN(1:first).*pi./180).*cos(bor)-...
%     cos(gnBN(1:first).*pi./180).*sin(bor).*cos(grBN(1:first).*pi./180)));
% if NboB>1
%      secend=length(BndrB{2,1});
%  
% x2_cB=(R.*cos(gnBN((first+1):first+secend).*pi/180).*sin(grBN(first+1:first+secend).*pi./180));
% 
% y2_cB=(R.*(sin(gnBN(first+1:first+secend).*pi./180).*cos(bor)-...
%     cos(gnBN(first+1:first+secend).*pi./180).*sin(bor).*cos(grBN(first+1:first+secend).*pi./180)));
% else
%  x2_cB=x1_cB;
%  y2_cB=y1_cB;
% end
% 
% x3_cB=(R.*cos(gnBN(first+secend+1:length(boundary)).*pi/180).*sin(grBN(first+secend+1:length(boundary)).*pi./180));
% 
% y3_cB=(R.*(sin(gnBN(first+secend+1:length(boundary)).*pi./180).*cos(bor)-...
%     cos(gnBN(first+secend+1:length(boundary)).*pi./180).*sin(bor)...
%     .*cos(grBN(first+secend+1:length(boundary)).*pi./180)));    
% end

% [BndrW,~,NboW,~] = bwboundaries(axmaskW,'noholes');
% for k=1:NboW
% if NboW>1
%         if length(BndrW{1,1})>length(BndrW{2,1})
%          n2=1;
%         else n2=2;
%          end
%     else n2=1;
%     end
%     boundary= vertcat(BndrW{:});
%     xbW=boundary(:,2);
%     ybW=boundary(:,1);
%    
% [grW,gnW]=findGrGn(xbW,ybW,CRPIX1,CRPIX2,B0,R);  
% BndHW{k}=[gnW grW];
% cgrW=mean(grW);
% crnW=mean(gnW);
% grWN=grW-cgrW;
% gnWN=gnW-crnW;
% bor =0;
% first=length(BndrW{1,1});
% 
% x1_cW=(R.*cos(gnWN(1:first).*pi/180).*sin(grWN(1:first).*pi./180));
% y1_cW=(R.*(sin(gnWN(1:first).*pi./180).*cos(bor)-...
%     cos(gnWN(1:first).*pi./180).*sin(bor).*cos(grWN(1:first).*pi./180)));
% if NboW>1
% x2_cW=(R.*cos(gnWN(first-1:length(boundary)).*pi/180).*sin(grWN(first-1:length(boundary)).*pi./180));
% y2_cW=(R.*(sin(gnWN(first-1:length(boundary)).*pi./180).*cos(bor)-...
%     cos(gnWN(first-1:length(boundary)).*pi./180).*sin(bor).*cos(grWN(first-1:length(boundary)).*pi./180)));    
% else
%  x2_cW=x1_cW;
%  y2_cW=y1_cW;
% end
% end

% axis equal
% load('centriskoordinatebitetristvis');
% load('centriskoordinatebiradialuristvis');
% fig_B(i)=figure, plot(x1, -y1 ),xlabel('Time'), ylabel('Area'),...
%            title('maskedB'), hold on; 
% plot(x1_c, -y1_c, '- b') 
% plot(x1_cB,-y1_cB, '- k');
% plot(x2_cB,-y2_cB, '- r');
% plot(x3_cB,-y3_cB, '- y');
% title(['figure ' num2str(i)]);
% saveas(fig_B(i),['figure_' num2str(i) '.jpg']);
close all
end

%% plot




% t=(1:length(bjami))./5;
% figure, plot(t,Areajami_maskB),xlabel('Time'), ylabel('Area'), title('maskedB')
% figure, plot(t,Areajami_maskW),xlabel('Time'), ylabel('Area'), title('maskedW')
% figure, plot(t,mandzili ),xlabel('Time'), ylabel('Area'), title('mandzilis cvlileba')

 %% 
% m_S1=S1/max(S1);
% m_Area_undep=Area_undep/max(Area_undep);
% figure, plot(t,m_S1, 'b'),xlabel('Time'), ylabel('Area'), title('our method'),hold on
% plot(t,m_Area_undep, 'g'),xlabel('Time'), ylabel('Area'), title('undep')
% %plot(t, Area_spoca),xlabel('Time'), ylabel('Area'), title('spoca')







