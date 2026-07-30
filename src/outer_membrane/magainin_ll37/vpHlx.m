% vpHlx.m
% Function to calculate the volume of a cylinder (alpha helical magainin) in nm^3

function volume = vpHlx(config)    
    
    %choose one and make the other comment:
    volume = pi * config.Rp^2 * config.Lp; 
    %volume = 2.5; %SHokoofeh estimation 

end