% ApSph.m - Function to calculate the surface area of Protegrin in the bulk

function area = ApSph(config)
    
    area = config.h1 * pi * (3*(config.c + config.b) - sqrt((3*config.c + config.b) .* (config.c + 3*config.b))) + 2 * pi * config.c .* config.b;
end