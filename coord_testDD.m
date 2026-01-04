th=pi/6;
phi=pi/6;

%% D_4

D_4x=-tan(phi)./cos(th)-tan(th);
D_4y=-1;
D_4z=-1;
%%  D'_4

Dp_4x=-tan(phi)./cos(th)-sin(th);
Dp_4y=tan(phi)./sin(th) -cos(th);
Dp_4z=-1;

%% D_4Dp_4v1
D_4Dp_v1x=D_4x-Dp_4x;
D_4Dp_v1y=D_4y-Dp_4y;
D_4Dp_v1z=D_4z-Dp_4z;
D_4Dp_v1=sqrt((D_4x-Dp_4x).^2+(D_4y-Dp_4y).^2+(D_4z-Dp_4z).^2);

%% D_4Dp_4v2

D_4Dp_v2x=-tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)+sin(th);
D_4Dp_v2y=-1-tan(phi)./sin(th) +cos(th);
D_4Dp_v2z=-1+1;
D_4Dp_v2=sqrt((D_4x-Dp_4x).^2+(D_4y-Dp_4y).^2+(D_4z-Dp_4z).^2);

d2=D_4Dp_v1-D_4Dp_v2

%% D_4Dp_4v3

D_4Dp_v3x=-(tan(th)+tan(phi)./cos(th))-(-tan(phi)./cos(th)-sin(th));
D_4Dp_v3y=(-1-(tan(phi)./sin(th) -cos(th)));
D_4Dp_v3z=-1+1;
D_4Dp_v3_1=sqrt((D_4Dp_v3x).^2+(D_4Dp_v3y).^2+(-1+1).^2);
D_4Dp_v3_2=sqrt((D_4Dp_v3x).^2+(D_4Dp_v3y).^2);

d3_1=D_4Dp_v1-D_4Dp_v3_1
d3_2=D_4Dp_v1-D_4Dp_v3_2

%% D_4Dp_4v4

D_4Dp_v4_1=(-(tan(th)+tan(phi)./cos(th))-(-tan(phi)./cos(th)-sin(th))).^2;
D_4Dp_v4_2=((-1-(tan(phi)./sin(th) -cos(th)))).^2;
%%%%%%%%%%%%%%%%%%
D_4Dp_v4_1_1=(-tan(th)-tan(phi)./cos(th)).^2;
D_4Dp_v4_1_2=(tan(phi)./cos(th)+sin(th)).^2;
D_4Dp_v4_1_3=2*(-tan(th)-tan(phi)./cos(th))*(tan(phi)./cos(th)+sin(th));
%%%%%%%
D_4Dp_v4_1_4=1;
D_4Dp_v4_1_5=(-tan(phi)./sin(th) +cos(th)).^2;
D_4Dp_v4_1_6=-2*(-tan(phi)./sin(th) +cos(th));
%%%%%%%%%%%%%%%%%%
D_4Dp_V4_1=sqrt(D_4Dp_v4_1+D_4Dp_v4_2);

D_4Dp_v4_2=sqrt(D_4Dp_v4_1_1+D_4Dp_v4_1_2+D_4Dp_v4_1_3 ...
    +D_4Dp_v4_1_4+D_4Dp_v4_1_5+D_4Dp_v4_1_6);

d4_1=D_4Dp_v1-D_4Dp_V4_1
d4_2=D_4Dp_v1-D_4Dp_v4_2


%% D_4Dp_4v5

D_4Dp_v5_1=1+1./(cos(th)).^2;
D_4Dp_v5_2=-2*tan(th)*sin(th);
%%%%%%%%%%%%%%%%%%
D_4Dp_v5_3=-2*(tan(phi)./sin(th)).*(cos(th)-1);
D_4Dp_v5_4=-2*cos(th);
D_4Dp_v5_5=(tan(phi)./sin(th)).^2;

D_4Dp_v5=sqrt(D_4Dp_v5_1+D_4Dp_v5_2+D_4Dp_v5_3+D_4Dp_v5_4+D_4Dp_v5_5);

d5=D_4Dp_v1-D_4Dp_v5

