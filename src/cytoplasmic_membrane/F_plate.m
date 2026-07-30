function F_plate_val = F_plate(sigma, config)
    % Plate free energy for infinite charged plane (thick double layer)
    % Used in reference state calculation
    
    lB = config.lB;
    kappa = config.kappa;
    
    % Surface potential for thick double layer
    Psi_0_thick = 2 * asinh(2*pi*lB*sigma / kappa);
    
    % Plate free energy (per unit area)
    F_plate_val = sigma * Psi_0_thick - ...
                  (kappa/(pi*lB)) * (cosh(Psi_0_thick/2) - 1);
end