% Free peptide's entropy function (without brush)
function y = EntFreeP1(config, p_con, xp)

    vp = vpSph(config);
    
    % Calculate the logarithm argument
    log_arg = vp * (p_con - (config.Ab / config.a^2) * config.Ct * xp);

    % Check for valid logarithm argument
    %if log_arg <= 0
    %    error('Logarithm argument is invalid: %f', log_arg);
    %end

    % Calculate the entropy term
    y = 1 / (config.Ct * config.V) * (((p_con * config.V * config.a^2) / config.Ab - config.Ct * config.V * xp) ...
        * log(log_arg) ...
        - ((p_con * config.V * config.a^2) / config.Ab - config.Ct * config.V * xp));
end 

