% Ternary binding free energy
function result = FBrush(config, xpB, xp, Omega, EpepB)

    phiB0_val = phiB0(config, xp, Omega);
    vb_val = vb(config);
    vpSph_val = vpSph(config);
    ApSph_val = ApSph(config);

    % Compute the result using the formul

    term1 = phiB0_val^3 / vb_val * vpSph_val;
    term2 = phiB0_val / vb_val^(2/3) * ApSph_val * EpepB;
    term3 = phiB0_val^2 / vb_val^(2/3) * ApSph_val;
    
    % Combine terms
    result = xpB * (term1 + term2 + term3);

end