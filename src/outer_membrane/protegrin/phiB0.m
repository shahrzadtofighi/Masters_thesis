% phiB0.m - the dimensionless brush monomer volume fraction
function phiB0_val = phiB0(config, xp, Omega)

    %sigmaB = 1 / (config.aLPS * (1 + Omega * xp));
    sigmaB = config.db^2 / (config.S * config.a^2 * (1 + Omega * xp));

    phiB0_val = sigmaB^(1 - config.alpha);
end

%I couldnt find this equation in shokoofe paper