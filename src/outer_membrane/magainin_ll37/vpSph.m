% vpSph.m - Function to calculate the volume of a sphere (for spherical
% magainin within the brush)- equivalent to cylindrical volume
function volume = vpSph(config)
    %choose one:
    %volume = (4/3) * pi * config.Rp^3; %as in suemin code - "WRONG"
    volume = pi * config.Rp^2 * config.Lp; %equivalent to cylindrical volume
    %volume = 2.5; %SHokoofeh estimation 

end