function F_WSC_S = F_WSC_S(sigma_I, sigma_S, alpha_1_S, config)
    % Calculate WSC area
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Total lipid counts
    L1_total = config.A1 / config.a_l;
    L2_total = (A_WSC - config.A1) / config.a_l;
    L_tot = A_WSC / config.a_l;
    
    % Charge conservation
    alpha_2_S = (config.alpha * L_tot - alpha_1_S * L1_total) / L2_total;
    
    % Ensure physical bounds
    alpha_2_S = max(1e-10, min(1-1e-10, alpha_2_S));
    alpha_1_S = max(1e-10, min(1-1e-10, alpha_1_S));
    
    % NUMBER OF ANIONIC LIPIDS as per paper
    L1 = alpha_1_S * L1_total;
    L2 = alpha_2_S * L2_total;
    
    % Charge densities
    sigma_1_S = -alpha_1_S / config.a_l;
    sigma_2_S = -alpha_2_S / config.a_l;
    
    % Electrostatic free energy
    F_el = F_el_S(sigma_1_S, sigma_2_S, sigma_I, sigma_S, config);
    
    % Mixing entropy using ANIONIC lipid counts
    entropy_1 = L1 * entropy_mix(alpha_1_S);
    entropy_2 = L2 * entropy_mix(alpha_2_S);
    
    % Total WSC free energy (no hydrophobic term)
    F_WSC_S = F_el + entropy_1 + entropy_2;
end

function S = entropy_mix(alpha)
    if alpha <= 1e-10 || alpha >= 1-1e-10
        S = 0;
    else
        S = alpha * log(alpha) + (1 - alpha) * log(1 - alpha);
    end
end