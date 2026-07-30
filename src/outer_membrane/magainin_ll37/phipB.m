% phipB.m - the dimensionless peptide volume fraction within the brush
function phipB_val = phipB(config, xpB, xp, Omega, Q)

   H0_val = H0(config, xp, Omega);         % Call H0 function using config
   vpSph_val = vpSph(config);              % Call vpSph function directly

   phipB_val = (vpSph_val * xpB) / (H0_val * config.a^2 * (1 + Omega * xp));

end
