% ApHlx.m
% Function to calculate the surface area protegrin in surface of membrane in nm^2

function area = ApHlx(config)
    
    area = config.h2 * pi * (3*(config.c + config.b) - sqrt((3*config.c + config.b) .* (config.c + 3*config.b))) + 2 * pi * config.c .* config.b;
end

