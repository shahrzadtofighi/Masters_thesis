function sigma_WSC_prime = sigma_WSC_prime(sigma_I, sigma_S, config, mode)
    % mode = 'I' or 'S'
    
    Q = config.Q;
    alpha_B = config.alpha;
    a_l = config.a_l;
    Ap = config.Ap;
    A_cell = config.A_cell;
    
    A_WSC = (1 + sigma_I * Ap) / (sigma_I + sigma_S);
    
    if sigma_I + sigma_S == 0
        error('Total surface density cannot be zero');
    end
    if ~ismember(mode, {'I', 'S'})
        error('Mode must be ''I'' or ''S''');
    end

    % Lipid area in WSC depends on mode
    if strcmp(mode, 'I')
        A_lipid_WSC = A_WSC - Ap;  % Mode I: peptide excludes lipids
    else % mode == 'S'
        A_lipid_WSC = A_WSC;        % Mode S: peptide doesn't exclude
    end
    
    numerator = (sigma_I + sigma_S - 1/A_cell)*Q - ...
                (alpha_B/a_l)*(1 - A_lipid_WSC/A_cell);
    
    denominator = 1 + sigma_I*Ap - A_WSC/A_cell;
    
    sigma_WSC_prime = numerator / denominator;
end