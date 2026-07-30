function config = get_config_LL37(varargin)

    % Physical constants
    config.NA = 6.023e23;
    config.V = 1e24;  % Total volume 1L converted to nm^3
    config.conv = config.NA * 1e-6 * 1e-24;  % Conversion from μM to molecules/nm^3
    config.convMg = 0.602e-3;  % Conversion from mM to molecules/nm^3
    config.convCt = 1e-21;  % Conversion from cells/mL to cells/nm^3
    
    % System parameters
    config.Ct = 1e5 * config.convCt;
    config.lB = 0.7;  % Bjerrum Length in nm
    config.aLPS = 1.66;  % Cross-sectional area of LPS in nm^2
    config.a = 0.64;  % Site length in nm
    config.KA = 240 / 4.114;  % Bilayer LPS constant (in pN/nm)
    
    % Ion parameters
    config.n1mol = 0.1;  % Salt concentration in Molar units
    config.n1 = config.n1mol * 0.602;  % Salt concentration in molecules/nm^3
    config.del1 = 0.3;  % Gap between ion and lipid interface in nm
    config.del2 = 0.25;  % Gap between divalent ion and lipid interface in nm
    config.delp = 0.4;  % Gap between peptide and lipid interface in nm
    config.r1 = 0.34;  % Hydrated radius of monovalent ions in nm
    config.r2 = 0.43;  % Hydrated radius of divalent ions in nm
    config.v1 = (4/3) * pi * (config.r1)^3;
    config.v2 = (4/3) * pi * (config.r2)^3;
    config.esp = 25 / (4 * pi);  % Shape parameter
    
    % Energy parameters
    config.H = -6;  % Hydrophobic energy for LL-37
    config.Ab = 2 * 6e-12 * 1e18;  % Two times the area of E. coli in nm^2
    config.EpepB = -0.3;  % Peptide-Brush interaction for LL-37 (CHANGED from -1)
    
    % Brush/LPS parameters
    config.S = 4;  % Number of sites every single brush chain occupies
    config.nr = 15;  % Repeat unit of O-antigen in wild LPS
    config.alpha = 3/5;  % Exponent scale
    config.db = 0.85;  % Diameter of each monosaccharide unit (nm)
    config.Nb = @(nr) 4 * nr + 8 + 4;  % Function handle for Nb
    
    % Peptide parameters - LL-37 SPECIFIC
    config.vp = 2.8;  % Volume of free peptide coil (nm^3) - LL-37
    config.Rp = 0.4;  % Radius of the cap of cylinder peptide (nm) - LL-37
    config.Lp = 5.6;  % Length of the cylinder peptide (nm) - LL-37
    config.Npp = 37;  % Number of amino acids - LL-37
    config.dp = 0.35;  % Diameter of amino acids (nm)
    
    % System charge parameters
    config.Q = 6;  % Charge parameter
    config.Omega = 6;  % Omega parameter
    config.Ach = @(S, xp) S * config.a^2 * (1 + config.Q * xp);
    
    % Peptide name for reference
    config.peptide_name = 'LL-37';
    
    % Parse optional input arguments to override defaults
    if nargin > 0
        for i = 1:2:length(varargin)
            if isfield(config, varargin{i})
                config.(varargin{i}) = varargin{i+1};
            else
                warning('Unknown parameter: %s', varargin{i});
            end
        end
    end
end