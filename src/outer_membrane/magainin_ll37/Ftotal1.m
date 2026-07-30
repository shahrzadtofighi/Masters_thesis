% Ftotal1.m - Total Free Energy for LPS without Brush

function y = Ftotal1(config, p_con, n2, x1, x2, xp, Omega, Q, H)
  
     % Debugging: Print input values
    %disp('Input values to Ftotal1:');
    %disp(['x1 = ', num2str(x1), ', x2 = ', num2str(x2), ', xp = ', num2str(xp)]);


     % Debugging: Print input values
    %disp('Input Values to Ftotal1:');
    %disp(['p_con = ', num2str(p_con)]);
    %disp(['n2 = ', num2str(n2)]);
    %disp(['x1 = ', num2str(x1)]);
    %disp(['x2 = ', num2str(x2)]);
    %disp(['xp = ', num2str(xp)]);
    %disp(['Ct = ', num2str(Ct)]);
    %disp(['Omega = ', num2str(Omega)]);
    %disp(['Q = ', num2str(Q)]);

    % Compute each component using the respective function files
    entro_val = Entro(config, n2, x1, x2, xp, Omega);
    fmean_val = Fmean(config, n2, x1, x2, xp, Omega, Q);
    flateral_val = Flateral(config, n2, x1, x2, xp, Omega, Q);
    ftrans_val = Ftrans(config, n2, x1, x2, xp, Omega, Q);
    fbulk_val = Fbulk(config, n2, x1, x2, xp, Q);
    entFreeP1_val = EntFreeP1(config, p_con, xp);

    % Debug: Print the contribution of each term
    %disp(['Entropy Term: ', num2str(entro_val)]);
    %disp(['Mean Field Term: ', num2str(fmean_val)]);
    %disp(['Lateral Interaction Term: ', num2str(flateral_val)]);
    %disp(['Transverse Term: ', num2str(ftrans_val)]);
    %disp(['Bulk Term: ', num2str(fbulk_val)]);
    %disp(['Free Peptide Term: ', num2str(entFreeP1_val)]);

    % Sum up all components for the total free energy
    y = entro_val + fmean_val + flateral_val + ftrans_val + fbulk_val + ...
        H * xp + config.a^2 * config.KA * (Omega * xp)^2 / 2 + entFreeP1_val;

end