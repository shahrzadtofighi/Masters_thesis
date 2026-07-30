function F_ref = F_ref(C_peptide, config)

    sigma_0 = -config.alpha / config.a_l;
    F_platee = F_plate(sigma_0, config);
    
    S_lipid_bulk = (1/config.a_l) * ...
                   (config.alpha * log(config.alpha) + ...
                    (1 - config.alpha) * log(1 - config.alpha));
    
    % All peptides free
    %A_total = config.N_cell * config.A_cell;
    %S_peptide_bulk = (config.V / A_total) * C_peptide * (log(config.vp * C_peptide) - 1);
    
    % Reference entropy
    %C_cell = (config.N_cell * config.A_cell) / config.V;
    %S_peptide_bulk = (1/C_cell) * C_peptide * (log(config.vp * C_peptide) - 1);

    % 3. Peptide entropy in bulk (Eq. 28, term 3) - CORRECTED
    N_p = C_peptide * config.V;  % Total peptides
    if N_p > 1e-10
        S_peptide_bulk = (1/(config.N_cell * config.A_cell)) * ...
                        (N_p * log(N_p * config.vp / config.V) - N_p);
    else
        S_peptide_bulk = 0;
    end


    F_ref = F_platee + S_lipid_bulk + S_peptide_bulk;
end