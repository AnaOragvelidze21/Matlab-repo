function [phi_cea,lambda_cea] = PL_cea(in_cea)

% input parateter is fits header 
% 'in.cea = fitsinfo([path t(i).name]);'
% uotput parameters are calculated from Carrington coordinates 
% and it's converted to Stonyhurst coordinates in pixels (mgoni)
% yovel konkretul pixelshi aris am pixelis koordinatis zoma


LONHG_cea = in_cea.PrimaryData.Keywords{41, 2};
LATHG_cea = in_cea.PrimaryData.Keywords{42, 2};
CRLN_OBS_cea = in_cea.PrimaryData.Keywords{60, 2};
CRLT_OBS_cea = in_cea.PrimaryData.Keywords{61, 2};
MAPSCALE_cea = in_cea.PrimaryData.Keywords{43, 2};
CRPIX1 = in_cea.PrimaryData.Keywords{39, 2};
CRPIX2 = in_cea.PrimaryData.Keywords{40, 2};
NAXIS1 = in_cea.PrimaryData.Keywords{4, 2};
NAXIS2 = in_cea.PrimaryData.Keywords{5, 2};
%-----------------------------------------------------
for i=1:NAXIS2
    for j=1:NAXIS1
        phi_cea(i,j) = LONHG_cea - CRLN_OBS_cea +...
            (j - CRPIX1) * MAPSCALE_cea;
        lambda_cea(i,j) = LATHG_cea - CRLT_OBS_cea +...
            (i - CRPIX2) * MAPSCALE_cea;
    end
end
%-----------------------------------------------------
end