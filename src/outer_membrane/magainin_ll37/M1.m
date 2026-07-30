% M1.m - will be used in Fmean
function result = M1(config, n2)
    % Define the integrand (avoids division by zero via eps)
    f1 = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2 + eps)) ./ sqrt(x.^2 + y.^2 + eps);
    
    % Full domain integration (covers all quadrants)
    result = integral2(f1, -config.a/2, config.a/2, -config.a/2, config.a/2, 'Method', 'auto', 'AbsTol', 1e-6, 'RelTol', 1e-4);
end

%function result = M1(config, n2) %more acurate version
    % Define the integrand (same as before)
 %   f = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2)) ./ sqrt(x.^2 + y.^2);
    
    % Integrate over the full domain [-a/2, a/2] × [-a/2, a/2] in one call
  %  result = integral2(f, -config.a/2, config.a/2, -config.a/2, config.a/2, ...
   %                   'Method', 'tiled', ...  % or 'iterated
   %                  'AbsTol', 1e-10, ...    % Adjust tolerances if needed
   %                 'RelTol', 1e-6);
%end