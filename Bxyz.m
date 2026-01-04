function [Bx,By,Bz] = Bxyz(Br,Bt,Bp,phi_cea,lambda_cea)


Bx = Br .* sin(pi/2-lambda_cea*pi/180) .* cos(phi_cea*pi/180) -...
    Bt .* cos(pi/2-lambda_cea*pi/180) .* cos(phi_cea*pi/180) -...
    Bp .* sin(phi_cea*pi/180);

By = Br .* sin(pi/2-lambda_cea*pi/180) .* sin(phi_cea*pi/180) -...
    Bt .* cos(pi/2-lambda_cea*pi/180) .* sin(phi_cea*pi/180) +...
    Bp .* cos(phi_cea*pi/180);

Bz = Br .* cos(pi/2-lambda_cea*pi/180) +...
    Bt .* sin(pi/2-lambda_cea*pi/180);
%-----------------------------------------------------
% % figure,imshow(Bx, [-200 200]),axis on
% Btot = sqrt(Br.^2 + Bt.^2 + Bp.^2);
% Btot_test = sqrt(Bx.^2 + By.^2 + Bz.^2);
% [r,c] = find(abs(Btot - Btot_test) > 1e-12)
% %-----------------------------------------------------
end