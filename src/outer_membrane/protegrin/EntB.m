% EntB.m - entropic free energy of peptides in the brush (ternary)

function y = EntB(config, xpB, xp, Omega, Q)
    % Calculate the ternary entropy 
    
    % Call phipB with necessary parameters
    phipB_val = phipB(config, xp, xpB, Omega, Q);
    
    % Call H0 with necessary parameters
    H0_val = H0(config, xp, Omega);
    
    % Call vpSph with Rp from config
    vpSph_val = vpSph(config);
    
    % Compute the ternary entropy
    y = xpB * log(phipB_val) ...
        + (H0_val * config.a^2 * (1 + Omega * xp) - vpSph_val * xpB) * log(1 - phipB_val);

end