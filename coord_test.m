th=pi/6
phi=pi/6

%% A_4

A_4x=tan(th)-tan(phi)./cos(th)
A_4y=1
A_4z=-1
%% 
%%%%%%%%%% A'_4

Ap_4x=-tan(phi)./cos(th)+sin(th)
Ap_4y=tan(phi)./sin(th) +cos(th)
Ap_4z=-1

%% A_4Ap_4v1
A_4Ap_v1x=A_4x-Ap_4x
A_4Ap_v1y=A_4y-Ap_4y
A_4Ap_v1z=A_4z-Ap_4z
A_4Ap_v1=sqrt((A_4x-Ap_4x).^2+(A_4y-Ap_4y).^2+(A_4z-Ap_4z).^2)

%% A_4Ap_4v2

A_4Ap_v2x=tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)-sin(th)
A_4Ap_v2y=1-tan(phi)./sin(th) -cos(th)
A_4Ap_v2z=-1+1
A_4Ap_v2=sqrt((A_4x-Ap_4x).^2+(A_4y-Ap_4y).^2+(A_4z-Ap_4z).^2)

d2=A_4Ap_v1-A_4Ap_v2

%% A_4Ap_4v3

A_4Ap_v3x=tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)-sin(th)
A_4Ap_v3y=1-tan(phi)./sin(th) -cos(th)
A_4Ap_v3z=-1+1
A_4Ap_v3_1=sqrt((tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)-sin(th)).^2+(1-tan(phi)./sin(th) -cos(th)).^2+(-1+1).^2)
A_4Ap_v3_2=sqrt((tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)-sin(th)).^2+(1-tan(phi)./sin(th) -cos(th)).^2)

d3_1=A_4Ap_v1-A_4Ap_v3_1
d3_2=A_4Ap_v1-A_4Ap_v3_2

%% A_4Ap_4v4

A_4Ap_v4_1=(tan(th)-tan(phi)./cos(th)+tan(phi)./cos(th)-sin(th)).^2
A_4Ap_v4_2=(1-tan(phi)./sin(th) - cos(th)).^2
%%%%%%%%%%%%%%%%%%
A_4Ap_v4_1_1=(tan(th)-tan(phi)./cos(th)).^2
A_4Ap_v4_1_2=(tan(phi)./cos(th)-sin(th)).^2
A_4Ap_v4_1_3=2*(tan(th)-tan(phi)./cos(th))*(tan(phi)./cos(th)-sin(th))
%%%%%%%
A_4Ap_v4_1_4=1
A_4Ap_v4_1_5=(tan(phi)./sin(th) + cos(th)).^2
A_4Ap_v4_1_6=-2*(tan(phi)./sin(th) + cos(th))
%%%%%%%%%%%%%%%%%%
A_4Ap_v4_1=sqrt(A_4Ap_v4_1+A_4Ap_v4_2)
A_4Ap_v4_2=sqrt(A_4Ap_v4_1_1+A_4Ap_v4_1_2+A_4Ap_v4_1_3 ...
    +A_4Ap_v4_1_4+A_4Ap_v4_1_5+A_4Ap_v4_1_6)

d4_1=A_4Ap_v1-A_4Ap_v4_1
d4_2=A_4Ap_v1-A_4Ap_v4_2


%% A_4Ap_4v5

A_4Ap_v5_1=1+1./(cos(th)).^2
A_4Ap_v5_2=-2*tan(th)*sin(th)
%%%%%%%%%%%%%%%%%%
A_4Ap_v5_3=2*tan(phi).*(cos(th)-1)./sin(th)
A_4Ap_v5_4=-2*cos(th)
A_4Ap_v5_5=(tan(phi)./sin(th)).^2

A_4Ap_v5=sqrt(A_4Ap_v5_1+A_4Ap_v5_2+A_4Ap_v5_3+A_4Ap_v5_4+A_4Ap_v5_5)

d5=A_4Ap_v1-A_4Ap_v5

