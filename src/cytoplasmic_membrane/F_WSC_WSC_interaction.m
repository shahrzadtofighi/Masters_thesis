function F_WSC_WSC = F_WSC_WSC_interaction(sigma_WSC, sigma_WSC_prime, R_WSC, config)
    % WSC-WSC interaction (Eq. 21)
    % Interaction between central WSC and rest of the membrane
    
    lB = config.lB;
    kappa = config.kappa;
    
    % Ensure physical values to prevent numerical issues
    sigma_WSC = max(-1/config.a_l, min(1/config.a_l, sigma_WSC));
    sigma_WSC_prime = max(-1/config.a_l, min(1/config.a_l, sigma_WSC_prime));
    R_WSC = max(config.R1, min(1e6, R_WSC));  % Reasonable bounds
    
    k_max = min(5.0/R_WSC, 10*kappa);
    %k_max = 5.0 / R_WSC;

    integrand = @(k) besselj(1, k*R_WSC).^2 ./ (k .* sqrt(k.^2 + kappa^2));
    
    try
        bessel_integral = integral(integrand, 0, k_max, ...
                                   'RelTol', 1e-6, 'AbsTol', 1e-8);
    catch
        % Fallback: use simpler approximation for large R_WSC
        bessel_integral = 1/(2*kappa) * (1 - exp(-kappa*R_WSC));
    end
    
    % The integral
    %bessel_integral = integral(integrand, 0, k_max, ...
                               %'RelTol', 1e-5, 'AbsTol', 1e-7);  % ← FIXED: relaxed tolerances
    
    % Full expression (Eq. 3.25)
    F_WSC_WSC = 2*pi^2*lB*sigma_WSC*sigma_WSC_prime*R_WSC^2 * ...
                (1/kappa - 2*bessel_integral);
    
    %fprintf('WSC-WSC: R_WSC=%.1f, sigma=%.3e, sigma_prime=%.3e, F=%.6f\n', ...
    %        R_WSC, sigma_WSC, sigma_WSC_prime, F_WSC_WSC);
end