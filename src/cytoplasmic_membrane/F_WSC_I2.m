function F_WSC_I = F_WSC_I(sigma_I, sigma_S, alpha_1_I, config)
    % Free energy of WSC for mode I (hydrophobically inserted)
    
    % Calculate WSC area
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Zone parameters - Total lipids in each zone
    L1_sites = (config.A1 - config.Ap) / config.a_l;
    L2_sites = (A_WSC - config.A1) / config.a_l;
    L_total_sites = (A_WSC - config.Ap) / config.a_l;
    
    % Conservation: determine alpha_2 from alpha_1 (Eq. 3.33)
    % This ensures total charge is conserved
    %alpha_2_I = (config.alpha * L_tot - alpha_1_I * L1_total) / L2_total;
    alpha_2_I = (config.alpha * L_total_sites - alpha_1_I * L1_sites) / L2_sites;
    
    % Ensure physical bounds (0 < alpha < 1)
    alpha_2_I = max(1e-10, min(1-1e-10, alpha_2_I));
    alpha_1_I = max(1e-10, min(1-1e-10, alpha_1_I));
    
    % Calculate NUMBER of ANIONIC lipids (not total lipids)
    L1 = alpha_1_I * L1_sites;  % Number of ANIONIC lipids in zone 1
    L2 = alpha_2_I * L2_sites;  % Number of ANIONIC lipids in zone 2
    
    % Charge densities (in units of e/nm²)
    sigma_1_I = -alpha_1_I / config.a_l;  % Negative because anionic
    sigma_2_I = -alpha_2_I / config.a_l;
    
    % Electrostatic free energy for mode I
    F_el = F_el_I(sigma_1_I, sigma_2_I, sigma_I, sigma_S, config);
    
    % Hydrophobic insertion energy (only for mode I)
    epsilon_term = config.epsilon_I;
    
    % Mixing entropy terms using TOTAL lipids (not just anionic)
    entropy_1 = L1 * entropy_mix(alpha_1_I);
    entropy_2 = L2 * entropy_mix(alpha_2_I);
    
    % Total WSC free energy (Eq. 1)
    F_WSC_I = F_el + epsilon_term + entropy_1 + entropy_2;
end

function S = entropy_mix(alpha)
    % Mixing entropy: α ln(α) + (1-α) ln(1-α)
    % Handle boundaries safely
    if alpha <= 1e-10
        S = 0;
    elseif alpha >= 1-1e-10
        S = 0;
    else
        S = alpha * log(alpha) + (1 - alpha) * log(1 - alpha);
    end
end