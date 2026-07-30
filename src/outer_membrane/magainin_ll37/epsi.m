% epsi.m - Shape parameter
function epsilon = epsi(Omega)
    epsilon = (Omega / pi) * (1 + 1 / Omega)^2;
end