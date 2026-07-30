function F_el = F_el_I(sigma_1, sigma_2, sigma_I, sigma_S, config)
    % Electrostatic free energy for mode I - Model 2di
    
    % WSC parameters
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    R_WSC = sqrt(A_WSC / pi);   

    % 1. Peptide self energy difference (bound - bulk)
    delta_F_p = F_peptide(config);
    
    % 2. Peptide-lipid interaction in zone 1
    sigma_p = config.Q / config.Ap;
    F_PL1 = F_peptide_lipid_I(sigma_p, sigma_1, config); 

    % 3. Lipid-lipid in zone 1 (as is - reference handled in F_total)
    F_L1 = F_lipid_zone1_I(sigma_1, config);
    
    % 4. Lipid-lipid in zone 2 (as is)
    F_L2 = F_lipid_zone2(sigma_2, R_WSC, config);
    
    % 5. WSC-WSC interactions - WSC charge density for MODE I
    sigma_WSC_I = (config.Q - config.alpha/config.a_l * (A_WSC - config.Ap)) / A_WSC;
    sigma_WSC_primee = sigma_WSC_prime(sigma_I, sigma_S, config, 'I');
    F_WSC_WSC = F_WSC_WSC_interaction(sigma_WSC_I, sigma_WSC_primee, R_WSC, config);
    
    % 6. Z1-Z2 interaction
    F_Z1_Z2 = F_zone1_zone2_I(config.Q/config.Ap, sigma_1, sigma_2, R_WSC, config);
    
    F_el = delta_F_p + F_PL1 + F_L1 + F_L2 + F_WSC_WSC + F_Z1_Z2;
end