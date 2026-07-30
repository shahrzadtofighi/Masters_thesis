% Entro.m - Entropy of bound particles
function y = Entro(config, n2, x1, x2, xp, Omega)

    eps_val = epsi(Omega);

    % Calculate the entropy contribution based on the provided formula
    term1 = x1 * log(x1 / (1 + Omega * xp) / (config.n1 * config.v1));
    term2 = x2 * log(x2 / (1 + Omega * xp) / (n2 * config.v2));
    term3 = xp * log(Omega * xp / (1 + Omega * xp));
    term4 = (1 + Omega * xp - x1 - x2 - Omega * xp) * log(1 - (x1 + x2 + Omega * xp) / (1 + Omega * xp));
    term5 = (1 - Omega) / Omega * (1 + Omega * xp - Omega * xp) * log(1 - Omega * xp / (1 + Omega * xp));
    term6 = -xp * (eps_val + 1);
    term7 = -(1 / Omega) * (1 + Omega * xp) * log(1 - Omega * xp / (1 + Omega * xp));
    term8 = ((1 + Omega * xp) / Omega) * eps_val / (1 - Omega * xp / (1 + Omega * xp));
    
    % Combine the terms
    y = term1 + term2 + term3 + term4 + term5 + term6 + term7 + term8;
end