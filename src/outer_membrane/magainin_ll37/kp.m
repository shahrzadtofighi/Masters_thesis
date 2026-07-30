% kp.m - Screening length

function kappa = kp(config, n2)
    kappa = sqrt(4 * pi * config.lB * (2 * config.n1 + 6 * n2));
end