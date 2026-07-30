% Fmean.m - Mean field free energy function

function y = Fmean(config, n2, x1, x2, xp, Omega, Q)

    k = kp(config, n2);
    Del = Dell(config, n2);
    M1_val = M1(config, n2);
    Mp_val = Mp(config, n2, Q);

    term1 = -config.lB * Del * (Mp_val - M1_val) / 2 * Q * xp * ...
            (x1 + 2 * x2 + Q * xp) / (1 + Omega * xp) / config.a^2;
    term2 = config.lB * Del * (pi / k - M1_val / 2) * ...
            (1 - x1 - 2 * x2 - Q * xp)^2 / (config.a^2 * (1 + Omega * xp));
    
    y = term1 + term2;
end