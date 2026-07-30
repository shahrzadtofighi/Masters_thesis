function F_WSC_I = F_WSC_I(sigma_I, sigma_S, alpha_1_I, config)
    % Free energy of WSC for mode I (hydrophobically inserted)
    % Based on Eq. (1) from paper
    
    % Calculate WSC area
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % Zone parameters
    L1 = (config.A1 - config.Ap) / config.a_l; % Number of lipids in zone 1 (ring)
    L2 = (A_WSC - config.A1) / config.a_l; % Number of lipids in zone 2
    L_tot = (A_WSC - config.Ap) / config.a_l; % Total lipids

    % Conservation: determine alpha_2 from alpha_1 (Eq. 3.33)
    alpha_2_I = (config.alpha * L_tot - alpha_1_I * L1) / L2;
    
    % Ensure physical bounds
    alpha_2_I = max(1e-10, min(1-1e-10, alpha_2_I));
    alpha_1_I = max(1e-10, min(1-1e-10, alpha_1_I));

    
    % Charge densities (in units of e)
    sigma_1_I = -alpha_1_I / config.a_l;
    sigma_2_I = -alpha_2_I / config.a_l;
    
    % Electrostatic free energy for mode I
    F_el = F_el_I(sigma_1_I, sigma_2_I, sigma_I, sigma_S, config);
    
    % Hydrophobic insertion energy (Eq. 1)
    epsilon_term = config.epsilon_I; % Only for mode I
    
    % Mixing entropy terms (Eq. 1)
    % Safe logarithm to avoid log(0)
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