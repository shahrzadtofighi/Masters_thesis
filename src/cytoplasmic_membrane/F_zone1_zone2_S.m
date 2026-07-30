function F_Z1_Z2 = F_zone1_zone2_S(sigma_1, sigma_2, R_WSC, config)
    R1 = config.R1;
    Q = config.Q;
    A1 = config.A1;
    lB = config.lB;
    kappa = config.kappa;
    
    sigma_net = (Q + sigma_1 * A1) / A1;
    
    integrand = @(k) (R1 .* besselj(1, k*R1)) ./ ...
                     (k .* sqrt(k.^2 + kappa^2)) .* ...
                     (R_WSC * besselj(1, k*R_WSC) - R1 * besselj(1, k*R1));
    
    % Finite upper limit
    k_max = 5 / min([R1, R_WSC]);

    F_Z1_Z2 = 8*pi^2*lB*sigma_net*sigma_2 * ...
               integral(integrand, 0, k_max, ...
                      'RelTol', 1e-5, 'AbsTol', 1e-7);


end