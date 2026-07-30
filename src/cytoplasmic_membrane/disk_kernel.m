function value = disk_kernel(k, R)
%DISK_KERNEL Numerically stable evaluation of R*J1(kR)/k.
%
% The expression has the finite limit R^2/2 as k approaches zero.
% A small-argument series is used to avoid the removable singularity.

    x = k .* R;

    value = zeros(size(k));

    %% Direct evaluation away from zero

    regular_indices = abs(x) >= 1e-4;

    value(regular_indices) = ...
        R .* besselj(1, x(regular_indices)) ...
        ./ k(regular_indices);

    %% Small-argument expansion near zero
    %
    % J1(x) = x/2 - x^3/16 + x^5/384 + ...
    %
    % Therefore:
    %
    % R*J1(kR)/k =
    % R^2/2 - k^2*R^4/16 + k^4*R^6/384 + ...

    small_indices = ~regular_indices;

    k_small = k(small_indices);

    value(small_indices) = ...
        R^2 / 2 ...
        - k_small.^2 * R^4 / 16 ...
        + k_small.^4 * R^6 / 384;
end