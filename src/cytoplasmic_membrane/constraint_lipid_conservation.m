function [c, ceq] = constraint_lipid_conservation(x, config)
    % Nonlinear constraints for fmincon
    % x = [sigma_I, sigma_S, alpha_1_I, alpha_1_S]
    
    sigma_I = x(1);
    sigma_S = x(2);
    alpha_1_I = x(3);
    alpha_1_S = x(4);
    
    % No inequality constraints
    c = [];
    
    % Equality constraints: lipid conservation for both modes
    % This ensures that the average lipid composition equals alpha_B
    
    A_WSC = (1 + sigma_I * config.Ap) / (sigma_I + sigma_S);
    
    % For mode I: lipids exclude peptide area
    L1_I = (config.A1 - config.Ap) / config.a_l;
    L2_I = (A_WSC - config.A1) / config.a_l;
    alpha_2_I = (config.alpha_B * (L1_I + L2_I) - alpha_1_I * L1_I) / L2_I;
    
    % For mode S: lipids include peptide area
    L1_S = config.A1 / config.a_l;
    L2_S = (A_WSC - config.A1) / config.a_l;
    alpha_2_S = (config.alpha_B * (L1_S + L2_S) - alpha_1_S * L1_S) / L2_S;
    
    % Constraints: alpha_2 must be in [0, 1]
    ceq = [
        max(0, alpha_2_I - 1);  % alpha_2_I <= 1
        max(0, -alpha_2_I);      % alpha_2_I >= 0
        max(0, alpha_2_S - 1);   % alpha_2_S <= 1
        max(0, -alpha_2_S)       % alpha_2_S >= 0
    ];
end