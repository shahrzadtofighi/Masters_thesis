% Equilibrium height with embedded sigmaB calculation
function equilibriumHeight = H0(config, xp, Omega)

    %sigmaB = 1 / (config.aLPS * (1 + Omega * xp));
    sigmaB = config.db^2 / (config.S * config.a^2 * (1 + Omega * xp)); 

    equilibriumHeight = config.Nb(config.nr) * config.db * sigmaB^config.alpha;

end
%maybe later sigmaB will need to change due to change in a