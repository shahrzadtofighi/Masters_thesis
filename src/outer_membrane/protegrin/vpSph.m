% vpSph.m - the volume of Protegrin within the brush
function volume = vpSph(config)

    volume = pi * config.c .* config.b .* config.h1;

end