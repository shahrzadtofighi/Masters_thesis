% EntB.m - entropic free energy of peptides in the brush (ternary)

%function y = EntB(config, xpB, xp, Omega, Q)
    
%    phipB_val = phipB(config, xp, xpB, Omega, Q);
%    H0_val = H0(config, xp, Omega);
%    vpSph_val = vpSph(config);
    
    % Compute the ternary entropy
%    y = xpB * log(phipB_val) ...
%        + (H0_val * config.a^2 * (1 + Omega * xp) - vpSph_val * xpB) * log(1 - phipB_val);

%end

function y = EntB(config, xpB, xp, Omega, Q)
    
    % Calculate required components
    H0_val = H0(config, xp, Omega);
    phipB_val = phipB(config, xpB, xp, Omega, Q);
    vpSph_val = vpSph(config);
    
    % Compute the entropy terms
    term1 = phipB_val * log(phipB_val);
    term2 = (1 - phipB_val) * log(1 - phipB_val);
    
    prefactor = (H0_val * config.a^2 * (1 + Q * xp)) / vpSph_val;
    y = prefactor * (term1 + term2);
end