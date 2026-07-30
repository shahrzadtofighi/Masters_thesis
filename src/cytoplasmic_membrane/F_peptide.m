function delta_F_p = F_peptide(config)
    % The direct computation of the triple integral in Equation 11 is very challenging. 
    % I used a Hankel transform stable Hankel reduction for peptide self-energy

    sigma_p = config.Q / config.Ap;
    Rp      = config.Rp;
    h       = config.h;
    kappa   = config.kappa;
    lB      = config.lB;
    Delta_e = config.Delta_eps;

    if Rp <= 0 || config.Q == 0
        delta_F_p = -F_random_coil(config);
        return
    end

    phi     = @(k) sqrt(k.^2 + kappa.^2);
    % D(k) = ∫_0^Rp r J0(k r) dr = Rp*J1(kRp)/k  ⇒ use series near 0
    Dsq = @(k) local_Dsq(k,Rp);

    Vt = @(k) (0.5 + Delta_e.*exp(-2*h.*phi(k))) ./ phi(k);
    integrand = @(k) k .* Dsq(k) .* Vt(k);

    % Map k∈[0,∞) to t∈[0,1): k=t/(1-t), dk = dt/(1-t)^2
    map = @(t) t./(1-t);
    jac = @(t) 1./(1-t).^2;

    I = quadgk(@(t) integrand(map(t)).*jac(t), 0, 1, ...
               'RelTol', 1e-7, 'AbsTol', 1e-9);

    F_bound = (2*pi)^2 * lB * sigma_p^2 * I;
    [F_bulk, R_eq] = F_random_coil(config);

    % store for debugging/analysis (Optional)
    if nargout > 1 || isfield(config, 'store_R_eq')
        config.R_eq_bulk = R_eq;  
    end

    delta_F_p = F_bound - F_bulk;
end

function y = local_Dsq(k,Rp)
    x = k.*Rp;
    y = zeros(size(k));
    m = abs(x) < 1e-4;                 % small-argument branch
    % D(k) = Rp^2*(J1(x)/x);  series: J1(x)/x = 1/2 - x^2/16 + x^4/384 - ...
    D_series = Rp^2 .* (0.5 - x.^2/16 + x.^4/384);
    y(m)  = D_series(m).^2;
    y(~m) = (Rp .* besselj(1,x(~m))./k(~m)).^2;
end