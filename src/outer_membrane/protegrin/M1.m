% M1.m
function result = M1(config, n2) %old version that might be wrong
    
    f1 = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2)) ./ sqrt(x.^2 + y.^2);
    
    part1 = integral2(f1, -config.a/2, 0, -config.a/2, 0);
    part2 = integral2(f1,  0,  config.a/2,  0,  config.a/2);
    
    result = 2 * (part1 + part2);
end

%function result = M1(config, n2) %more acurate version
    % Define the integrand (same as before)
 %   f = @(x, y) exp(-kp(config, n2) * sqrt(x.^2 + y.^2)) ./ sqrt(x.^2 + y.^2);
    
    % Integrate over the full domain [-a/2, a/2] × [-a/2, a/2] in one call
  %  result = integral2(f, -config.a/2, config.a/2, -config.a/2, config.a/2, ...
   %                   'Method', 'tiled', ...  % or 'iterated'
   %                  'AbsTol', 1e-10, ...    % Adjust tolerances if needed
   %                 'RelTol', 1e-6);
%end