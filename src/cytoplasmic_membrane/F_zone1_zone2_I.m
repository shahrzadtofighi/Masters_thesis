function F_Z1_Z2 = F_zone1_zone2_I(sigma_p, sigma_1, sigma_2, R_WSC, config)
    Rp = config.Rp;
    R1 = config.R1;
    lB = config.lB;
    kappa = config.kappa;
    
    % Part 1: P-L2 interaction
    integrand_PL2 = @(k) (Rp .* besselj(1, k*Rp)) ./ ...
                         (k .* sqrt(k.^2 + kappa^2)) .* ...
                         (R_WSC * besselj(1, k*R_WSC) - R1 * besselj(1, k*R1));
    
    % Use finite upper limit (Bessel functions decay rapidly)
    k_max = 5 / min([Rp, R1, R_WSC]);  % Adaptive upper limit

    F_PL2 = 8*pi^2*lB*sigma_p*sigma_2 * ...
            integral(integrand_PL2, 0, k_max, ...
                    'RelTol', 1e-5, 'AbsTol', 1e-7);

    % Part 2: L1-L2 interaction
    integrand_L1L2 = @(k) (1 ./ (k .* sqrt(k.^2 + kappa^2))) .* ...
                         (R1 * besselj(1, k*R1) - Rp * besselj(1, k*Rp)) .* ...
                          (R_WSC * besselj(1, k*R_WSC) - R1 * besselj(1, k*R1));
    
    F_L1L2 = 8*pi^2*lB*sigma_1*sigma_2 * ...
             integral(integrand_L1L2, 0, k_max, ...
                     'RelTol', 1e-5, 'AbsTol', 1e-7); 

    F_Z1_Z2 = F_PL2 + F_L1L2;

end