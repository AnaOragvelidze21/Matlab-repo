clc; 
close all;
imtool close all;
clear;
workspace;
spoca_number='0_CH_0000023309'
spoca_name=strcat('SPoCA_v1.',spoca_number);
dirName=strcat('D:\Python_Folder_test-aia_2025\',spoca_name,'\AIA\Limbprep\')
% [filename,dirName]= uigetfile(...
% {'*.fits', 'fits files (8.fits)'},...
% 'Select FITS file');
% if isequal(filename,0)
%     return
% end

flist=dir(strcat(dirName, '*.fits'));
c = struct2cell(flist);
b=c(1,:);
b=string(b);
b=sort(b);
element=(strcat(dirName, b));
s = rfits(char(element(1)));
R0=round(s.r_sun);
X0=round(s.x0_mp+1);
Y0=round(s.x0_mp+1);
%% 
R00=1580;
radius = linspace(-1,1,2*R00);
ko=numel(b);
intprof=zeros(ko,numel(radius));
for k=1:ko
    s = rfits(char(element(1)));
    R0=round(s.r_sun);
    im=fitsread(char(element(k)));
    intprof(k,:)=imresize(im(Y0,X0-R0:X0+R0-1),[1 2*R00]);   
    k
end
%% 
figure
plot(radius,intprof)
%% 
mintprof=mean(intprof,1);
smintprof=(mintprof+fliplr(mintprof))/2;
%% 

figure
plot(radius,smintprof)

%% fitting
smint=smintprof(R00+1:end); %marjvena naxevari
radiu=linspace(0,1,R00);    %Sesabamisi radiusi
smint=smint-min(smint);     %minimumis gamokleba
smint(1)=0;                 %centrSi yvelaze naklebi unda iyos
[fitresult,gof,xData,yData]=createFit(radiu,smint)

%^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^fitting
% [xData, yData] = prepareCurveData( radiu, smint );
% 
% % Set up fittype and options.
% ft = fittype( 'a*(-1+exp(b*x))', 'independent', 'x', 'dependent', 'y' );
% opts = fitoptions( 'Method', 'NonlinearLeastSquares' );
% opts.Display = 'Off';
% opts.StartPoint = [0.0951305220227113 0.948235740566397];
% 
% % Fit model to data.
% [fitresult, gof] = fit( xData, yData, ft, opts );
% 
% % Plot fit with data.
% figure( 'Name', 'untitled fit 1' );
% h = plot( fitresult, xData, yData );
% legend( h, 'smint vs. radiu', 'untitled fit 1', 'Location', 'NorthEast', 'Interpreter', 'none' );
% % Label axes
% xlabel( 'radiu', 'Interpreter', 'none' );
% ylabel( 'smint', 'Interpreter', 'none' );
% grid on
%% 
coeffvl=coeffvalues(fitresult);

 fnca=coeffvl(1).*(exp(coeffvl(2)*radiu)-1);
% fnca=coeffvl(1).*exp(coeffvl(2)*radiu) +coeffvl(3).*exp(coeffvl(4)*radiu) ;
% fnca=fitresult;
fnc=[fliplr(fnca), fnca(:,2:end)];

V = fnc; 

n = floor(numel(V)/2); 

r = [n:-1:0, 1:n]; 

eri = bsxfun(@(x,y)(sqrt(x.^2+y.^2)),r,r');

img_ax = interp1(r(1:n+1),V(1:n+1),eri);

img_ax(isnan(img_ax)) = 0;

figure
imshow(img_ax,[])

save('img_ax.mat','img_ax')
%% 



k=36%:ko
s = rfits(char(element(k)));
R0=round(s.r_sun);
im=fitsread(char(element(k)));
img=im;
img(:)=0;
im_ax=imresize(img_ax,[2*R0 2*R0]);
img(size(img,1)/2-R0:size(img,1)/2+R0-1,size(img,1)/2-R0:size(img,1)/2+R0-1)=im_ax;
    
imcor=im-img;
   
k

%% 

figure
subplot(1,2,1)
imshow(imcor,[0 1000])
subplot(1,2,2)
imshow(im,[0  1000])
%% 




 namefile=strcat('limb_',spoca_name,'.fits');
    
 fitswrite(img,char(strcat('D:\Python_Folder_test-aia_2025\',spoca_name,'\',namefile)))