% FBrushS.m - primary binding free energy
function result = FBrushS(config, xp, Omega, EpepB)

    phiB0_val = phiB0(config, xp, Omega);
    vb_val = vb(config);
    vpHlx_val = vpHlx(config);
    ApHlx_val = ApHlx(config);

    result = (xp / 2) * ( ...
             phiB0_val^3 / vb_val * vpHlx_val + ...
             phiB0_val^2 / vb_val^(2/3) * ApHlx_val) ;
    %+ ...
    %         (phiB0_val   / vb_val^(2/3) * ApHlx_val * EpepB );
end