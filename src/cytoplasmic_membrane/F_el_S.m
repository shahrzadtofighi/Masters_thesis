function F_el = F_el_S(sigma_1, sigma_2, sigma_I, sigma_S, config)
    % Electrostatic free energy for mode S - Model 3di
    
    % WSC parameters
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    R_WSC = sqrt(A_WSC / pi);   
    
    % 1. Peptide self energy (same as mode I)
    delta_F_p = F_peptide(config);
    
    % 2. Combined P-L1 + L1-L1 for zone 1 (Eq. 3.15)
    F_PL1_L1 = F_peptide_lipid_S(sigma_1, config);

    % 3. Lipid-lipid in zone 2 (same as mode I)
    F_L2 = F_lipid_zone2(sigma_2, R_WSC, config);
    
    % 4. WSC-WSC interactions (same formula as mode I)- WSC charge density for MODE S
    sigma_WSC_S = (config.Q - config.alpha/config.a_l * A_WSC) / A_WSC;
    sigma_WSC_primee = sigma_WSC_prime(sigma_I, sigma_S, config, 'S');
    F_WSC_WSC = F_WSC_WSC_interaction(sigma_WSC_S, sigma_WSC_primee, R_WSC, config);
    
    % 5. Z1-Z2 interaction 
    F_Z1_Z2 = F_zone1_zone2_S(sigma_1, sigma_2, R_WSC, config);
    
    % Total electrostatic energy
    F_el = delta_F_p + F_PL1_L1 + F_L2 + F_WSC_WSC + F_Z1_Z2;
end