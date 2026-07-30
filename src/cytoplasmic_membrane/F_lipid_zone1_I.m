function F_L1 = F_lipid_zone1_I(sigma_1, config)
    % Lipid-lipid interaction in zone 1 for mode I (Eq. 17)
    % Zone 1 is an annular ring from Rp to R1
    
    Rp = config.Rp;
    R1 = config.R1;
    lB = config.lB;
    kappa = config.kappa;
    
    % Integrand from Eq. 3.18
    integrand = @(k) (1 ./ (k .* sqrt(k.^2 + kappa^2))) .* ...
                     (R1 * besselj(1, k*R1) - Rp * besselj(1, k*Rp)).^2;
        
    % Use finite upper limit
    %k_max = 50 / min([Rp, R1]); 
    k_max = max(5/min([Rp, R1]), 10*kappa);  % Capture both geometric and screening scales
    %k_max = 5.0 / Rp;
    
    % Coefficient: 4*pi^2*lB*sigma_1^2
    F_L1 = 4*pi^2*lB*sigma_1^2 * ...
           integral(integrand, 0, k_max, ...
                    'RelTol', 1e-5, 'AbsTol', 1e-7);  % Relaxed tolerances
end