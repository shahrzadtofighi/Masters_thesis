% Ftrans.m - transverse free energy component

function result = Ftrans(config, n2, x1, x2, xp, Omega, Q)

Del = Dell(config, n2);
    
    % Determine effective Q for ion-pairing energy
    if Q < Omega
        Q_eff = Q;
        alfa = 1;
    else
        Q_eff = Omega;
        alfa = Q - Omega + 1;
        %alfa = Q / Omega;
    end

    % Debugging: Print Q, Omega, and alfa
    %fprintf('Q = %d, Omega = %d, alfa = %.2f\n', Q, Omega, alfa);
    
    % Adjust delp based on lattice dilation
    delp_eff = alfa * config.delp;
    
    % Compute the transverse free energy using the formula
    result = -config.lB * Del * x1 / config.del1 - ...
             config.lB * Del * 2 * x2 / config.del2 - ...
             config.lB * Del * Q_eff * xp / delp_eff;
end