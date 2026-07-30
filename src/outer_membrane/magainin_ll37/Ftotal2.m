% Total Free Energy for LPS + Brush
function y = Ftotal2(config, p_con, n2, x1, x2, xp, xpB, Omega, Q, EpepB, H)
    % Call each component from its respective function file
    % Entropy contribution
    entropy = Entro(config, n2, x1, x2, xp, Omega);
    meanField = Fmean(config, n2, x1, x2, xp, Omega, Q);
    lateral = Flateral(config, n2, x1, x2, xp, Omega, Q);
    transverse = Ftrans(config, n2, x1, x2, xp, Omega, Q);
    bulk = Fbulk(config, n2, x1, x2, xp, Q); 
    primaryBrush = FBrushS(config, xp, Omega, EpepB);
    ternaryBrush = FBrush(config, xpB, xp, Omega, EpepB);
    entropyBrush = EntB(config, xpB, xp, Omega, Q);
    entropyFreePeptide = EntFreeP(config, p_con, xp, xpB);


        % Debug: Print contributions of each term
    %disp('Contributions to Ftotal2:');
    %disp(['Entropy: ', num2str(entropy)]);
    %disp(['MeanField: ', num2str(meanField)]);
    %disp(['Lateral: ', num2str(lateral)]);
    %disp(['Transverse: ', num2str(transverse)]);
    %disp(['Bulk: ', num2str(bulk)]);
    %disp(['PrimaryBrush: ', num2str(primaryBrush)]);
    %disp(['TernaryBrush: ', num2str(ternaryBrush)]);
    %disp(['EntropyBrush: ', num2str(entropyBrush)]);
    %disp(['EntropyFreePeptide: ', num2str(entropyFreePeptide)]);

   


     %Combine all terms to get the total free energy
    y = entropy + meanField + lateral + transverse + bulk ...
        + H * xp + config.a^2 * config.KA * (Omega * xp)^2 / 2 ...
        + primaryBrush + ternaryBrush + entropyBrush + entropyFreePeptide ;

         %Combine all terms to get the total free energy
    %y = entropy + meanField + lateral + transverse + bulk ...
    %    + H * xp + config.a^2 * config.KA * (Omega * xp)^2 / 2 ...
    %    + entropyBrush + entropyFreePeptide ;

    %fprintf('>>> [Ftotal2] p_con = %.3e | n2 = %.3e | xp = %.3g | xpB = %.3g\n', p_con, n2, xp, xpB);
end

