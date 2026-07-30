% kp.m
function kappa = kp(lB, n1, n2)
    %   lB: Bjerrum length (nm)
    %   n1: Concentration of 1:1 salt (e.g., NaCl) in molecules/nm³
    %   n2: Concentration of 2:1 salt (e.g., MgCl2) in molecules/nm³

    kappa = sqrt(4 * pi * lB * (2 * n1 + 6 * n2));

end