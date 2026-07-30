% FBrush.m - ternary binding free energy
function result = FBrush(config, xpB, xp, Omega, EpepB_ter)

    % Brush volume fraction before ternary peptide insertion
    phiB0_val = phiB0(config, xp, Omega);

    % Brush monomer volume
    vb_val = vb(config);

    % Spherical peptide volume and surface area
    vpSph_val = vpSph(config);
    ApSph_val = ApSph(config);

    % Ternary brush free energy
    result = xpB * ( ...
             phiB0_val^3 / vb_val * vpSph_val + ...
             phiB0_val^2 / vb_val^(2/3) * ApSph_val + ...
             phiB0_val   / vb_val^(2/3) * ApSph_val * EpepB_ter );

end