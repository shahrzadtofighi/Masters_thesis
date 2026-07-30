% Free peptide's entropy function (with LPS brush)
function y = EntFreeP(config, p_con, xp, xpB)

    % Suemin Code: 
    %term1 = (p_con * config.V * config.a^2) / config.Ab;
    %term2 = config.Ct * config.V * (xp + xpB);
    %log_argument = config.vp * (p_con - (config.Ab / config.a^2) * config.Ct * (xp + xpB));
    %y = 1 / (config.Ct * config.V) * ((term1 - term2) * log(log_argument) - (term1 - term2));

    %Suemin revised code
    %multiplier = (p_con * config.V * config.a^2) / config.Ab - config.Ct * config.V * (xp + xpB);
    %log_argument = config.vp * (p_con - (config.Ab / config.a^2) * config.Ct * (xp + xpB));
    %y = (1 / (config.Ct * config.V)) * (multiplier * (log(log_argument) - 1));

    % My Calculation
    C_cell = (config.Ab * config.Ct) / config.a^2;
    z = p_con - C_cell * (xp + xpB);
    y = 1/(C_cell* config.V) * config.V * z * (log(config.vp * z) - 1);

    %for MIC0
    %z = p_con;  % All peptides are free since cell density ~ 0
    %y = z * (log(config.vp * z) - 1);

end