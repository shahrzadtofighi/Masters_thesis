% vb.m - the monomer volume
function volume = vb(config)
    % Calculate the volume of a monomer unit based on its diameter db
    volume = config.db^3;
end