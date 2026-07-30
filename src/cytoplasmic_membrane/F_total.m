function F_total = F_total(sigma_I, sigma_S, alpha_1_I, alpha_1_S, C_peptide, config)
    
    % 1. WSC free energies for both modes
    F_WSC_I_val = F_WSC_I(sigma_I, sigma_S, alpha_1_I, config);
    F_WSC_S_val = F_WSC_S(sigma_I, sigma_S, alpha_1_S, config);
    
    % 2. Membrane deformation energy
    F_def = 0.5 * config.KA * (sigma_I * config.Ap)^2;
    
    % 3. Translational entropy of bound peptides (terms 4-5 in eq 27)
    % Avoid log(0) with safe bounds
    if sigma_I * config.Ap > 1e-10
        S_I = sigma_I * log(sigma_I * config.Ap);
    else
        S_I = 0;
    end
    
    if sigma_S * config.Ap > 1e-10
        S_S = sigma_S * log(sigma_S * config.Ap);
    else
        S_S = 0;
    end
    
    % 4. Entropy of empty binding sites (term 6 in eq 27)
    sigma_max = config.sigma_max;  % Maximum surface density
    sigma_empty = sigma_max - sigma_I - sigma_S;
    
    if sigma_empty > 1e-10 && (sigma_I + sigma_S)/sigma_max < 1 - 1e-10
        S_empty = sigma_empty * log(1 - ((sigma_I + sigma_S)/sigma_max));
    else
        S_empty = 0;
    end
    
    % 5. Translational entropy of free peptides in bulk (term 7 in eq 27)
    N_p = C_peptide * config.V;  % Total peptides = C_p × V
    N_bound = config.N_cell * config.A_cell * (sigma_I + sigma_S);
    N_free = N_p - N_bound;
    
    if N_free > 1e-10
        S_free = (1/(config.N_cell * config.A_cell)) * ...
                 (N_free * log(N_free * config.vp / config.V) - N_free);
    else
        S_free = 0;
    end


    % 6. Reference free energy
    F_reff = F_ref(C_peptide, config); 

    % Total free energy (Eq. 27)
    F_total = sigma_I * F_WSC_I_val + ...
              sigma_S * F_WSC_S_val + ...
              F_def + ...
              S_I + S_S + S_empty + ...
              S_free - ...
              F_reff;

end