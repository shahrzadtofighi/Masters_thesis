% Fbulk.m - Self energy of free peptides and ions in the bulk

function y = Fbulk(config, n2, x1, x2, xp, Q)
    
    k = kp(config, n2);
    Del = Dell(config, n2);
    M1_val = M1(config, n2);
    Mp_val = Mp(config, n2, Q);

    % Individual terms
    term1 = x1 * config.lB * (Del - 1) / (2 * config.del1);
    term2 = x1 * config.lB * k / (1 + k * config.r1) / 2;
    term3 = x2 * 4 * config.lB * (Del - 1) / (2 * config.del2);
    term4 = x2 * 4 * config.lB * k / (1 + k * config.r2) / 2;
    term5 = xp * Q * config.lB * (Del - 1) * (1 / config.delp + (Mp_val - M1_val) / config.a^2) / 2;
    term6 = xp * Q * config.lB * k / (1 + k * config.r1) / 2;
    
    % Combine terms
    y = term1 + term2 + term3 + term4 + term5 + term6;
end