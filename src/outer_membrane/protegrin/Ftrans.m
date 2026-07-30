function result = Ftrans(config, n2, x1, x2, xp, Omega, Q)

    Del = Dell(config, n2);

    % Effective number of peptide charges that can form ion pairs.
    % For Q > Omega, not all peptide charges can pair with LPS charges.
    Q_eff = min(Q, Omega);

    % Bilayer-coupling / lattice correction.
    % From a(Np) = a0 / sqrt(1 + c*Omega*Np/N0)
    % with xp = Np/N0.
    alpha = sqrt(1 + config.c_bilayer * Omega * xp);

    delp_eff = alpha * config.delp;

    result = -config.lB * Del * x1 / config.del1 ...
             -config.lB * Del * 2 * x2 / config.del2 ...
             -config.lB * Del * Q_eff * xp / delp_eff;
end