% Equilibrium height with embedded sigmaB calculation

function H0_val = H0(config, xp, Omega)
    % 1. Calculate area per brush chain (Ach)
    Ach = config.S * config.a^2 * (1 + Omega * xp);
    % 2. Compute grafting density (sigmaB)
    sigmaB = config.db^2 / Ach;
    % 3. Calculate equilibrium height
    H0_val = config.Nb(config.nr) * config.db * sigmaB^config.alpha;
end