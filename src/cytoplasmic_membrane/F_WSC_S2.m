function F_WSC_S = F_WSC_S(sigma_I, sigma_S, alpha_1_S, config)
    % Free energy of WSC for mode S (surface adsorbed)
    
    % Calculate WSC area (same formula, shared between modes)
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Zone parameters for mode S:
    % Peptide sits on top, zone 1 area still includes peptide footprint
    L1_sites = config.A1 / config.a_l;           % TOTAL lipids in zone 1
    L2_sites = (A_WSC - config.A1) / config.a_l; % TOTAL lipids in zone 2
    L_total_sites = A_WSC / config.a_l;                  % TOTAL lipids in WSC
    
    % Conservation: determine alpha_2 from alpha_1
    % Uses TOTAL lipid counts for charge conservation
    %alpha_2_S = (config.alpha * L_tot - alpha_1_S * L1_total) / L2_total;
    alpha_2_S = (config.alpha * L_total_sites - alpha_1_S * L1_sites) / L2_sites;

    % Ensure physical bounds
    alpha_2_S = max(1e-10, min(1-1e-10, alpha_2_S));
    alpha_1_S = max(1e-10, min(1-1e-10, alpha_1_S));
    
    % Calculate NUMBER of ANIONIC lipids (for reference, though not directly used)
    L1_anionic = alpha_1_S * L1_sites;  % Anionic lipids in zone 1
    L2_anionic = alpha_2_S * L2_sites;  % Anionic lipids in zone 2
    
    % Charge densities (negative because anionic)
    sigma_1_S = -alpha_1_S / config.a_l;
    sigma_2_S = -alpha_2_S / config.a_l;
    
    % Electrostatic free energy for mode S
    F_el = F_el_S(sigma_1_S, sigma_2_S, sigma_I, sigma_S, config);
    
    % Mixing entropy terms - uses TOTAL lipid counts
    % Entropy is about mixing ALL lipids (anionic + zwitterionic)
    entropy_1 = L1_anionic * entropy_mix(alpha_1_S);
    entropy_2 = L2_anionic * entropy_mix(alpha_2_S);
    
    % Total WSC free energy (no hydrophobic term for surface mode)
    F_WSC_S = F_el + entropy_1 + entropy_2;
end

function S = entropy_mix(alpha)
    if alpha <= 1e-10 || alpha >= 1-1e-10
        S = 0;
    else
        S = alpha * log(alpha) + (1 - alpha) * log(1 - alpha);
    end
end