clc
clear all
m=300;
po = 'D:\AR-11476\magnetogram\';
t1 = dir('D:\AR-11476\magnetogram\*.fits');
%% value
for i=1 %:length(t1)
    disp(i)
    im = fitsread([po t1(i).name]);
    in = fitsinfo([po t1(i).name]);
    [im,b,b1,b_val,b_ind] =jsocdata_treshold(im,m);
%%    
Area_jsocdata(i)=sum(sum((1.33*1e+5.* b_ind))); %km^2
bjami(i)=sum(sum(b));
b_valjami(i)=sum(sum(b_val));
nakadi_jsoc(i)=sum(sum(b_val.*(1.33*1e+5.* b_ind)));
nakadi_unsigned_jsoc(i)=sum(sum(b.*(1.33*1e+5.* b_ind)));
fluxbalance_spoca= nakadi_jsoc./nakadi_unsigned_jsoc;
 end
 %% plot Area
%  t=(1:length(bjami))./5;
%  figure, plot(t, Area_jsocdata),xlabel('Time'), ylabel('Area'), title('jsoc data')
%  figure, plot(t, bjami),xlabel('Time'), ylabel('field'), title('jsoc data')
