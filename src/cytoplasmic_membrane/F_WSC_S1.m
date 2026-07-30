function F_WSC_S = F_WSC_S(sigma_I, sigma_S, alpha_1_S, config)
    % Free energy of WSC for mode S (surface adsorbed)
    % Based on Eq. (1) from paper
    
    % Calculate WSC area (same formula, shared between modes)
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Zone parameters for mode S:
    % Peptide sits on top, zone 1 area still includes peptide footprint
    L1 = config.A1 / config.a_l;           % Lipids in zone 1
    L2 = (A_WSC - config.A1) / config.a_l; % Lipids in zone 2
    L_tot = A_WSC / config.a_l;            % Total lipid capacity
    
    % Conservation: determine alpha_2 from alpha_1 (Eq. 3.33)
    % ∫(α - ᾱ)dA = 0 over the WSC
    alpha_2_S = (config.alpha * L_tot - alpha_1_S * L1) / L2;
    
    % Ensure physical bounds
    alpha_2_S = max(1e-10, min(1-1e-10, alpha_2_S));
    alpha_1_S = max(1e-10, min(1-1e-10, alpha_1_S));
    
    % Charge densities
    sigma_1_S = -alpha_1_S / config.a_l;
    sigma_2_S = -alpha_2_S / config.a_l;
    
    % Electrostatic free energy for mode S
    F_el = F_el_S(sigma_1_S, sigma_2_S, sigma_I, sigma_S, config);
    
    % Mixing entropy terms - use helper function for safety
    entropy_1 = L1 * entropy_mix(alpha_1_S);
    entropy_2 = L2 * entropy_mix(alpha_2_S);
    
    % Total WSC free energy (Eq. 1)
    F_WSC_S = F_el + entropy_1 + entropy_2;
end

function S = entropy_mix(alpha)
    if alpha <= 1e-10 || alpha >= 1-1e-10
        S = 0;
    else
        S = alpha * log(alpha) + (1 - alpha) * log(1 - alpha);
    end
end