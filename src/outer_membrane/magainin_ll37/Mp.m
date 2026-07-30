% Mp.m - will be used in Fmean
%function result = Mp(config, n2, Q) %old verion might be wrong
%    f1 = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2)) ./ sqrt(x.^2 + y.^2);
    
%    ans1 = integral2(f1, -Q * config.a / 2, 0, -config.a/2, 0);
%    ans2 = integral2(f1, 0, Q * config.a / 2, 0, config.a/2);
    
%    result = 2 * (ans1 + ans2);
%end

%function result = Mp(config, n2, Q) %more acurate version

%    f = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2)) ./ sqrt(x.^2 + y.^2);
    
    % Full domain integration (matches Mathematica's NIntegrate)
%    result = integral2(f, ...
%                     -Q*config.a/2, Q*config.a/2, ...  % x limits
%                     -config.a/2, config.a/2, ...      % y limits
%                     'Method', 'iterated', ...         % Mathematica-like method
%                     'AbsTol', 1e-10, 'RelTol', 1e-6); % Adjust tolerances as needed
%end

function result = Mp(config, n2, Q) 
    % Define the integrand (avoids division by zero via eps)
    f1 = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2 + eps)) ./ sqrt(x.^2 + y.^2 + eps);
    
    % Direct integration over the rectangular domain
    % x: -Q*a/2 to Q*a/2, y: -a/2 to a/2
    result = integral2(f1, -Q * config.a / 2, Q * config.a / 2, -config.a / 2, config.a / 2, 'Method', 'auto', 'AbsTol', 1e-6, 'RelTol', 1e-4);
end