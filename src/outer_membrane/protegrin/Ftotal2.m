% Total Free Energy for LPS + Brush
function y = Ftotal2(config, p_con, n2, x1, x2, xp, xpB, Omega, Q, EpepB_pri, EpepB_ter, H)   

    % Entropy contribution
    entropy = Entro(config, n2, x1, x2, xp, Omega);
    meanField = Fmean(config, n2, x1, x2, xp, Omega, Q);
    lateral = Flateral(config, n2, x1, x2, xp, Omega, Q);
    transverse = Ftrans(config, n2, x1, x2, xp, Omega, Q);
    bulk = Fbulk(config, n2, x1, x2, xp, Q); 
    primaryBrush = FBrushS(config, xp, Omega, EpepB_pri);
    ternaryBrush = FBrush(config, xpB, xp, Omega, EpepB_ter);
    entropyBrush = EntB(config, xpB, xp, Omega, Q);
    entropyFreePeptide = EntFreeP(config, p_con, xp, xpB);
   
    % Combine all terms to get the total free energy
    y = entropy + meanField + lateral + transverse + bulk ...
        + H * xp + config.a^2 * config.KA * (Omega * xp)^2 / 2 ...
        + primaryBrush + ternaryBrush + entropyBrush + entropyFreePeptide;

end

