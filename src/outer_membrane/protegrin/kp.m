% kp.m - Screening length

function kappa = kp(config, n2)
    kappa = sqrt(4 * pi * config.lB * (2 * config.n1 + 6 * n2));
    %kappa = 1;  % 1 nm⁻¹ (equivalent to 1/10 Å⁻¹) %its wrong i guess
end