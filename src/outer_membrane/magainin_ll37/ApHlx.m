% ApHlx.m - Function to calculate the surface area of a cylinder (alpha helical magainin) 

function area = ApHlx(config)
    area = 2 * pi * config.Rp * config.Lp + 2 * pi * config.Rp^2;
end
