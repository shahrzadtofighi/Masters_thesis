function config = get_config_melittin_nm()
    % --- Physical Constants (in nm, K, elementary charge units) ---
    config.T = 300; % Temperature (K)
    config.NA = 6.022e23; % Avogadro's number
    
    % Use fundamental constants to calculate Bjerrum length in nm
    k_boltzmann_J_per_K = 1.38e-23;
    epsilon_0_F_per_m = 8.85e-12; %Vacume permitivity
    elementary_charge_C = 1.6e-19;
    config.eps_w = 80; % Water dielectric constant
    lB_meters = elementary_charge_C^2 / (4*pi*epsilon_0_F_per_m*config.eps_w*k_boltzmann_J_per_K*config.T);
    config.lB = lB_meters * 1e9; % Bjerrum length in nm (~0.71 nm)
    %config.lB = 0.71;

    % --- Unit System & Conversions ---
    config.V = 1e24; % Total system volume in nm³ (equivalent to 1 Liter)
    
    % Conversion from µM (micromoles/L) to a concentration in molecules/nm³
    config.conv_uM_to_molecules_per_nm3 = (1e-6 * config.NA) / config.V; % ~6.022e-7

    % Conversion from Molar to molecules/nm³
    config.conv_M_to_molecules_per_nm3 = config.NA / config.V;  % = 6.022e-1
    
    % Conversion from milliMolar to molecules/nm³
    config.conv_mM_to_molecules_per_nm3 = config.conv_M_to_molecules_per_nm3 * 1e-3;
        
    % Conversion from cells/mL to the TOTAL NUMBER of cells in the 1L volume
    config.conv_cells_per_mL_to_Ncell = 1000; % Factor is (1 L / 1 mL)
    
    % --- Peptide Parameters (Melittin) ---
    config.Q = 5; 
    config.N = 26;
    config.Ap = 2.4; % Area (nm²)
    config.Rp = sqrt(config.Ap/pi); % Radius (nm)
    %config.vp = 2 ; % Volume of a free peptide in bulk consistant with LPS
    %config.vp = 36 ; % Volume of a free peptide in bulk (nm³), from 33³ Å³
    %config.epsilon_I = -14; % Hydrophobic insertion energy (kBT)
    config.epsilon_I = -18; % Hydrophobic insertion energy (kBT)

    % --- Membrane Parameters (Bacterial) ---
    config.a_l = 0.71; % Lipid headgroup area (nm²)
    config.alpha = 0.3; % Average anionic lipid fraction
    %config.KA = 240 / 4.114; % Area stretch modulus (kBT/nm²), from 0.58 kBT/Å²
    config.KA = 57.8; % Bilayer LPS constant (in pN/nm)
    config.P_L_star = 0.02; % P/L* threshold for membrane rupture
    
    % --- Model 2d Specific Parameters ---
    config.eps_l = 2; % Lipid dielectric constant
    config.h = 0.3; % Gap for image charges (nm)
    config.Delta_eps = (config.eps_w - config.eps_l)/(config.eps_w + config.eps_l);
    
    % --- Cell Parameters ---
    config.A_cell = 1.2e7; % Bacterial cell surface area (nm²), from 1.2e9 Å²
    
    % --- Geometric Zone Parameters (Derived) ---
    config.mu = config.a_l / (2*pi*config.lB*config.alpha); % Gouy-Chapman length (nm)
    config.R1 = config.Rp + config.mu; % Zone 1 outer radius (nm)
    config.A1 = pi * config.R1^2; % Zone 1 area (nm²)
    
    % --- Other Derived Parameters ---
    config.sigma_max = 1/config.Ap;  % Maximum peptide surface coverage (1/nm²)

end