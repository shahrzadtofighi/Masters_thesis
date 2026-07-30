function F_WSC_S = F_WSC_S(sigma_I, sigma_S, alpha_1_S, config)
    % Free energy of WSC for mode S (surface adsorbed)
    
    % Calculate WSC area (same formula, shared between modes)
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % --- CORRECTED: Zone parameters for mode S ---
    % Peptide sits on top, but still occupies area - lipids can't be underneath!
    L1_sites = config.A1 / config.a_l;  % CORRECT
    L2_sites = (A_WSC - config.A1) / config.a_l;         % TOTAL lipids in zone 2
    L_total_sites = (A_WSC - config.Ap) / config.a_l;    % EXCLUDES total peptide area
    
    % Conservation: determine alpha_2 from alpha_1
    alpha_2_S = (config.alpha * L_total_sites - alpha_1_S * L1_sites) / L2_sites;

    % Ensure physical bounds
    alpha_2_S = max(1e-10, min(1-1e-10, alpha_2_S));
    alpha_1_S = max(1e-10, min(1-1e-10, alpha_1_S));
    
    % Calculate NUMBER of ANIONIC lipids
    L1_anionic = alpha_1_S * L1_sites;
    L2_anionic = alpha_2_S * L2_sites;
    
    % Charge densities
    sigma_1_S = -alpha_1_S / config.a_l;
    sigma_2_S = -alpha_2_S / config.a_l;
    
    % Electrostatic free energy for mode S
    F_el = F_el_S(sigma_1_S, sigma_2_S, sigma_I, sigma_S, config);
    
    % --- CORRECTED: Mixing entropy should use TOTAL lipid counts ---
    entropy_1 = L1_anionic * entropy_mix(alpha_1_S);    % Use TOTAL sites, not just anionic
    entropy_2 = L2_anionic * entropy_mix(alpha_2_S);    % Use TOTAL sites, not just anionic
    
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