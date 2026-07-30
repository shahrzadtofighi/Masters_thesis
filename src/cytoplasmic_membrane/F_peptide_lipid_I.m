function F_PL1 = F_peptide_lipid_I(sigma_p, sigma_1, config)
    % Peptide-lipid interaction in zone 1 for mode I (Eq. 3.14)
    
    Rp = config.Rp;
    R1 = config.R1;
    lB = config.lB;
    kappa = config.kappa;
    
    integrand = @(k) ...
        (Rp .* besselj(1, k*Rp) ./ (k .* sqrt(k.^2 + kappa^2))) .* ...
        (R1 * besselj(1, k*R1) - Rp * besselj(1, k*Rp));

    k_max = max(100/R1, 10*kappa);  % Capture both geometric and screening scales
    %k_max = 50 / R1;  
    
    try
        F_PL1 = 8*pi^2*lB*sigma_p*sigma_1 * ...
               integral(integrand, 0, k_max, ...
                        'RelTol', 1e-6, 'AbsTol', 1e-8);
    catch
        % Fallback for numerical issues
        F_PL1 = 8*pi^2*lB*sigma_p*sigma_1 * (R1^2 - Rp^2) / (2*kappa);
    end

    %fprintf('P-L1: sigma_p=%.3e, sigma_1=%.3e, F=%.6f\n', ...
    %        sigma_p, sigma_1, F_PL1);

    %F_PL1 = 8*pi^2*lB*sigma_p*sigma_1 * ...
     %      integral(integrand, 0, k_max, ...
     %               'RelTol', 1e-5, 'AbsTol', 1e-7);  % Relaxed tolerances
end