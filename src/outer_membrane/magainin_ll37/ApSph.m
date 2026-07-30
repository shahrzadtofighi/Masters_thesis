% ApSph.m - Function to calculate the surface area of a sphere

function area = ApSph(config)

    %choose one and make the others comment:

    %area = 4 * pi * config.Rp^2; %as in suemin code - WRONG
    %area = 8.9; % as in shokoofeh paper - estimation
    %area = 4 * pi * ((3 * config.Rp^2 * config.Lp) / 4)^(2/3); %as in shokoofeh paper - equation
    area = 2 * pi * config.Rp * config.Lp + 2 * pi * config.Rp^2; %as Helix
end