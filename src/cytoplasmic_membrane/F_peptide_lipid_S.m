function F_PL1_L1_combined = F_peptide_lipid_S(sigma_1, config)
    % Combined P-L1 and L1-L1 interaction for mode S (Eq. 3.15)
    
    R1 = config.R1;
    A1 = config.A1;
    Q = config.Q;
    lB = config.lB;
    kappa = config.kappa;
    
    % Net charge density in zone 1: peptide + lipids
    sigma_net = (Q + sigma_1 * A1) / A1;
    
    % Peptide charge smeared over A1
    sigma_P_A1 = Q / A1;
    
    % Integrand from Eq. 3.15
    integrand = @(k) besselj(1, k*R1).^2 ./ (k .* sqrt(k.^2 + kappa^2));
    
    %k_max = 50 / R1; 
    k_max = max(100/R1, 10*kappa);  % Capture both geometric and screening scales

    % Combined term (Eq. 3.15)
    F_PL1_L1_combined = 4*pi^2*lB*(sigma_net^2 - sigma_P_A1^2)*R1^2 * ...
           integral(integrand, 0, k_max, ...
                    'RelTol', 1e-5, 'AbsTol', 1e-7);  % Relaxed tolerances
end