% Dell.m - to calculate the dielectric discontinuity

function dielectric = Dell(config, n2)

    dielectric = 2; %as Smart estimated
    %kappa_value = kp(config, n2); % Use kp function with config
    %dielectric = 2 * (1 / 40 + kappa_value * 40) / (2 / 40 + kappa_value * 40);
    %dielectric = 2 * (0.9512 + kappa_value * 8) / (2 * 0.9512 + kappa_value * 8);
end

%it looks like d in the previous code was 80, in Shokoofeh paper it was
%mentioned as 8nm, i replaced it with 8 and used the more acurate equation
%for eta as shokoofe mentioned in paper, previous etta was for Softmatter
%paper