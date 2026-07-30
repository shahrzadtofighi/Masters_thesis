function [F_bulk, R_eq] = F_random_coil(config)
    % Random coil free energy in bulk (Eq. 3.36 from Appendix A.2)
    
    N = config.N;          % Number of amino acids (melittin)
    b = 0.41;         % Amino acid bond length (nm)
    Q = config.Q;    % Peptide charge
    lB = config.lB;  % Bjerrum length
    kappa = config.kappa; % Inverse Debye length
    
    % Minimize F_PE with respect to R_chain to find equilibrium
    F_PE = @(R_chain) (3/(2*N*b^2)) * R_chain^2 - ...
                      (Q*kappa*lB)/2 + ...
                      (Q^2*lB/R_chain) * log(1 + 6*R_chain/(N*b^2*kappa));
    
    % Find equilibrium chain size
    options = optimset('Display', 'off', 'TolX', 1e-10);
    %R_eq = fminbnd(F_PE, 1, 1000, options); % Search between 1 and 1000 Å
    R_eq = fminbnd(F_PE, 0.01, 100, options); % Search 0.1 to 100 nm

    % Equilibrium free energy
    F_bulk = F_PE(R_eq);
end