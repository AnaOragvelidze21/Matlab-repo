function [Br,Bt,Bp] = Brtp(Bx,By,Bz,phi_cea,lambda_cea)


Br = Bx .* sin(pi/2-lambda_cea*pi/180) .* cos(phi_cea*pi/180) +...
    By .* sin(pi/2-lambda_cea*pi/180) .* sin(phi_cea*pi/180) +...
    Bz .* cos(pi/2-lambda_cea*pi/180);

Bt = -(Bx .* cos(pi/2-lambda_cea*pi/180) .* cos(phi_cea*pi/180) +...
    By .* cos(pi/2-lambda_cea*pi/180) .* sin(phi_cea*pi/180) -...
    Bz .* sin(pi/2-lambda_cea*pi/180));

Bp = -Bx .* sin(phi_cea*pi/180) +...
    By .* cos(phi_cea*pi/180);

%-----------------------------------------------------
% % B0_cart = sqrt(Bx.^2 + By.^2 + Bz.^2);
% % B0_sphr = sqrt(Br.^2 + Bt.^2 + Bp.^2);
% % BB = B0_sphr ./ B0_cart;
% %-----------------------------------------------------
end