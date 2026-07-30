function F_WSC_I = F_WSC_I(sigma_I, sigma_S, alpha_1_I, config)
    % Free energy of WSC for mode I (hydrophobically inserted)
    
    % PAPER EQUATION: Keep as is
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % But let's verify what this represents:
    total_lipid_area = 1;  % Normalized
    total_peptide_area = sigma_I * config.Ap;
    total_WSC_area_paper = (total_lipid_area + total_peptide_area) / (sigma_I + sigma_S);
    
    % This suggests A_WSC is the area per peptide in the WSC region
    % So total WSC area would be: A_WSC_total = A_WSC * (sigma_I + sigma_S)
    
    % --- Zone calculations need careful interpretation ---
    % If A_WSC is area per peptide, then:
    A_WSC_total = A_WSC * (sigma_I + sigma_S);  % Total WSC area
    %fprintf('Debug: A_WSC=%.6f, A_WSC_total=%.6f\n', A_WSC, A_WSC_total);
    
    % Zone parameters - these should use TOTAL areas
    L1_sites = (config.A1 - config.Ap) / config.a_l;
    L2_sites = (A_WSC_total - config.A1) / config.a_l;  % Use TOTAL area
    L_total_sites = (A_WSC_total - config.Ap) / config.a_l;
    
    % Continue with your original conservation...
    alpha_2_I = (config.alpha * L_total_sites - alpha_1_I * L1_sites) / L2_sites;
    
    % Ensure physical bounds
    alpha_2_I = max(1e-10, min(1-1e-10, alpha_2_I));
    alpha_1_I = max(1e-10, min(1-1e-10, alpha_1_I));
    
    % Calculate NUMBER of ANIONIC lipids
    L1 = alpha_1_I * L1_sites;
    L2 = alpha_2_I * L2_sites;
    
    % Charge densities
    sigma_1_I = -alpha_1_I / config.a_l;
    sigma_2_I = -alpha_2_I / config.a_l;
    
    % Electrostatic free energy
    F_el = F_el_I(sigma_1_I, sigma_2_I, sigma_I, sigma_S, config);
    
    % Hydrophobic insertion energy 
    epsilon_term = config.epsilon_I;
    
    % Mixing entropy
    entropy_1 = L1 * entropy_mix(alpha_1_I);
    entropy_2 = L2 * entropy_mix(alpha_2_I);
    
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