function F_ref = F_ref(C_peptide, config)
    sigma_0 = -config.alpha / config.a_l;
    F_platee = F_plate(sigma_0, config);
    
    S_lipid_bulk = (1/config.a_l) * ...
                   (config.alpha * log(config.alpha) + ...
                    (1 - config.alpha) * log(1 - config.alpha));
    
    % Peptide entropy per unit area (matching outer membrane model structure)
    C_cell = (config.N_cell * config.A_cell) / config.V;  % "Cell concentration"
    
    if C_peptide > 1e-30
        S_peptide_bulk = (1/C_cell) * C_peptide * (log(config.vp * C_peptide) - 1);
    else
        S_peptide_bulk = 0;
    end
    
    F_ref = F_platee + S_lipid_bulk + S_peptide_bulk;
end