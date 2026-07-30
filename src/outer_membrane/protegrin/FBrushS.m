% FBrushS.m - primary binding free energy
function result = FBrushS(config, xp, Omega, EpepB_pri)

    % Brush volume fraction before peptide insertion
    phiB0_val = phiB0(config, xp, Omega);
    
    % Brush monomer volume
    vb_val = vb(config);
    
    % Helical/cylindrical peptide volume and surface area
    vpHlx_val = vpHlx(config);
    ApHlx_val = ApHlx(config);

    % Primary brush free energy
    result = (xp / 2) * ( ...
             phiB0_val^3 / vb_val * vpHlx_val + ...
             phiB0_val^2 / vb_val^(2/3) * ApHlx_val + ...
             phiB0_val   / vb_val^(2/3) * ApHlx_val * EpepB_pri );

end