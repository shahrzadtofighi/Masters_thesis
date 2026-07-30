function F_WSC_I = F_WSC_I(sigma_I, sigma_S, alpha_1_I, config)
    % Calculate WSC area
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Total lipid counts in each zone
    L1_total = (config.A1 - config.Ap) / config.a_l;
    L2_total = (A_WSC - config.A1) / config.a_l;
    L_tot = (A_WSC - config.Ap) / config.a_l;
    
    % Charge conservation to find alpha_2_I
    alpha_2_I = (config.alpha * L_tot - alpha_1_I * L1_total) / L2_total;
    
    % Ensure physical bounds
    alpha_2_I = max(1e-10, min(1-1e-10, alpha_2_I));
    alpha_1_I = max(1e-10, min(1-1e-10, alpha_1_I));
    
    % NUMBER OF ANIONIC LIPIDS as per paper
    L1 = alpha_1_I * L1_total;  % Anionic lipids in zone 1
    L2 = alpha_2_I * L2_total;  % Anionic lipids in zone 2
    
    % Charge densities
    sigma_1_I = -alpha_1_I / config.a_l;
    sigma_2_I = -alpha_2_I / config.a_l;
    
    % Electrostatic free energy
    F_el = F_el_I(sigma_1_I, sigma_2_I, sigma_I, sigma_S, config);
    
    % Hydrophobic insertion energy
    epsilon_term = config.epsilon_I;
    
    % Mixing entropy using ANIONIC lipid counts (as per paper)
    entropy_1 = L1 * entropy_mix(alpha_1_I);
    entropy_2 = L2 * entropy_mix(alpha_2_I);
    
    % Total WSC free energy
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