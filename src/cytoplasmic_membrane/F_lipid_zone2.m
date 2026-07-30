function F_L2 = F_lipid_zone2(sigma_2, R_WSC, config)
    % Lipid-lipid interaction in zone 2 (Eq. 18)
    % Zone 2 is an annular ring from R1 to R_WSC
    % Same for both mode I and mode S
    
    R1 = config.R1;
    lB = config.lB;
    kappa = config.kappa;

    k_max = 5 / min([R1, R_WSC]);

    integrand = @(k) (1 ./ (k .* sqrt(k.^2 + kappa^2))) .* ...
                     (R_WSC * besselj(1, k*R_WSC) - R1 * besselj(1, k*R1)).^2;    
   
    F_L2 = 4*pi^2*lB*sigma_2^2 * ...
           integral(integrand, 0, k_max, ...
                    'RelTol', 1e-5, 'AbsTol', 1e-7);  % Relaxed tolerances


end