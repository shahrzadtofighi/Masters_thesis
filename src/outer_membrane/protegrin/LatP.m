%LateralPressure 
function LateralPressure= LatP(config, Omega, xp)
    LateralPressure = config.KA * (Omega * xp);
end