% vpHlx.m - the volume of Protegrin in the membrane

function volume = vpHlx(config)    
    
    volume = pi * config.c .* config.b .* config.h2;


end