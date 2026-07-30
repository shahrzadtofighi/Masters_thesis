% sumFunc.m 
function result = sumFunc(config, n2)
    % First term: double sum (i=1:10, j=0:i) with prefactor 8
    term1 = 0;
    for i = 1:10
        for j = 0:i
            term = (-1)^(i + j - 1);
            term = term * exp(-kp(config, n2) * config.a * sqrt(i^2 + j^2));
            term = term / (config.a * sqrt(i^2 + j^2));
            term1 = term1 + term;
        end
    end
    term1 = term1 * 8 * 0.5; % Multiply by 8 and 1/2
    
    % Second term: single sum (i=1:10) with prefactor 4
    term2 = 0;
    for i = 1:10
        term = (-1)^(i - 1);
        term = term * exp(-kp(config, n2) * config.a * i);
        term = term / (config.a * i);
        term2 = term2 + term;
    end
    term2 = term2 * 4 * 0.5; % Multiply by 4 and 1/2
    
    % Third term: single sum (i=1:10) with prefactor 4 (sqrt(2) term)
    term3 = 0;
    for i = 1:10
        term = (-1)^(i + i - 1); % This equals (-1)^(2i-1) = -1 for all i
        term = term * exp(-kp(config, n2) * config.a * sqrt(2) * i);
        term = term / (config.a * sqrt(2) * i);
        term3 = term3 + term;
    end
    term3 = term3 * 4 * 0.5; % Multiply by 4 and 1/2
    
    result = term1 - term2 - term3;
end