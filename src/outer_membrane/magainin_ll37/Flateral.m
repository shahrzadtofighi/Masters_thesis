% Flateral.m
% Function to calculate the Flateral component based on input parameters

function result = Flateral(config, n2, x1, x2, xp, Omega, Q)

    Del = Dell(config, n2);
    summation_result = sumFunc(config, n2);
    
    % Calculate the Flateral result using the provided formula
    result = -config.lB * Del * 2 * x2 * ...
             (1 + Omega * xp - x1 - x2 - Q * xp) / (1 + Omega * xp) * summation_result;
end