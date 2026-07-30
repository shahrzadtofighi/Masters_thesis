# Reproducibility Guide

## Reproducibility Goal

A user should eventually be able to:

1. Download a clean copy of the repository.
2. Open the repository in MATLAB.
3. Initialize the required paths.
4. Run an individual figure or table entry point.
5. Generate the corresponding numerical data and visual output.

## Software Environment

The original calculations were developed using:

- MATLAB R2025
- MATLAB Optimization Toolbox
- `fmincon` for constrained free-energy minimization
- `pchip` for shape-preserving interpolation of MIC thresholds

## Running the Calculations

Each computational thesis result will have an entry point named according to its figure or table number.

Examples of the planned naming convention are:

```matlab
figure_2_1
figure_3_2
figure_4_1
table_4_1
```

The entry-point files will be stored under the corresponding chapter directory in `scripts/`.

## Outer-Membrane Numerical Procedure

For the outer-membrane model, equilibrium binding densities are obtained by minimizing the total free energy using `fmincon`.

The computational procedure should preserve:

- Non-negativity constraints on all binding densities
- Upper bounds determined by maximum site occupancy
- Warm-start continuation between successive peptide concentrations
- The active peptide, ion, brush, and membrane parameters
- Convergence tolerances used in the submitted calculations

The thesis reports convergence criteria requiring the objective-function change and optimization step size to be smaller than \(10^{-10}\) at the reported solution.

The low-density MIC is determined when the equilibrium interfacial peptide coverage first reaches the selected disruption threshold. Finite-cell-density predictions include the corresponding inoculum-effect relation.

## Cytoplasmic-Membrane Numerical Procedure

For the cytoplasmic-membrane model, equilibrium is obtained by minimizing the total free energy with respect to:

- Inserted peptide surface density
- Surface-bound peptide density
- Local anionic-lipid fraction in zone 1
- Local anionic-lipid fraction in zone 2

The procedure should preserve:

- Non-negativity constraints
- The peptide-density upper bound \(\sigma_{\max}=1/A_p\)
- Lipid-conservation constraints
- Warm-start continuation between peptide concentrations
- The distinction between inserted and surface-bound peptides

The MIC is defined using the inserted peptide population. It is obtained by `pchip` interpolation between the two peptide concentrations that bracket the disruption threshold.


## MATLAB-Version Sensitivity

Different MATLAB releases may use different solver defaults or numerical implementations.

To reduce version-dependent behavior, the final code should explicitly record:

- The selected `fmincon` algorithm
- Constraint tolerance
- Optimality tolerance
- Step tolerance
- Maximum iterations
- Maximum function evaluations
- Interpolation settings
- Initial guesses and continuation order

Any meaningful difference between MATLAB releases should be documented rather than hidden.

## Data Reproducibility

Experimental and generated data must remain separate.

Experimental LL-37 measurements should only be included after permission for public release has been confirmed. Generated model data should record the script and parameter set that produced it.