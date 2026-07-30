%will be used in lateral correlation 
function result = sumFunc(config, n2)
    result = 0;
    for i = 1:10 % Finite approximation of infinite sum
        for j = 0:i % j starts at 0 and goes up to i
            % Determine k(i,j)
            if j == 0 || i == j
                k = 4;
            else
                k = 8;
            end
            
            k_val = kp(config, n2);

            % Calculate the term
            term = (-1)^(i + j - 1);
            term = term * exp(-k_val * config.a * sqrt(i^2 + j^2));
            term = term / (config.a * sqrt(i^2 + j^2));
            term = term * k;
            
            result = result + term;
        end
    end
    result = result * 0.5; % Multiply by 1/2 at the end
end