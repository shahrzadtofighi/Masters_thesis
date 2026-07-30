# Model Parameters

This document summarizes the active parameter values in the MATLAB configuration files used for the outer-membrane and cytoplasmic-membrane models.

Values are reported as implemented in the code. Literature sources and thesis equation references will be added after the source files are organized.

## General Conventions

- Lengths are expressed in nanometres.
- Areas are expressed in nm².
- Volumes are expressed in nm³.
- Energies are expressed in units of \(k_\mathrm{B}T\), unless stated otherwise.
- Peptide and ion concentrations are converted to molecules per nm³.
- Cell concentrations are converted from cells/mL according to the convention used by each model.

# Outer-Membrane LPS-Brush Model

## Shared Physical and Membrane Parameters

| Code symbol | Meaning | Active value | Unit or definition |
|---|---|---:|---|
| `NA` | Avogadro constant | \(6.023\times10^{23}\) | molecules/mol |
| `V` | Volume of one litre | \(10^{24}\) | nm³ |
| `conv` | Micromolar concentration conversion | \(6.023\times10^{-7}\) | molecules/nm³ per µM |
| `convMg` | Millimolar concentration conversion | approximately \(6.02\times10^{-4}\) | molecules/nm³ per mM |
| `convCt` | Cell-concentration conversion | \(10^{-21}\) | cells/nm³ per cells/mL |
| `Ct` | Default bacterial cell concentration | \(10^5\) | cells/mL before conversion |
| `lB` | Bjerrum length | 0.7 | nm |
| `aLPS` | LPS cross-sectional area | 1.66 | nm² |
| `a` | Lattice-site length | 0.64 or 0.644 | nm |
| `KA` | Area-stretch modulus | \(240/4.114\) | approximately 58.34 \(k_\mathrm{B}T/\mathrm{nm}^2\) |
| `n1mol` | Default background monovalent salt concentration | 0.1 | M |
| `n1` | Converted monovalent salt concentration | approximately 0.0602 | molecules/nm³ |
| `Ab` | Bacterial membrane surface area | \(1.2\times10^7\) | nm² |

The Protegrin configuration uses `a = 0.644` nm, while the Magainin II and LL-37 configurations use `a = 0.64` nm. This difference must be reviewed before the final release.

## Ion Parameters

| Code symbol | Meaning | Active value | Unit |
|---|---|---:|---|
| `del1` | Monovalent-ion distance from the interface | 0.30 | nm |
| `del2` | Divalent-ion distance from the interface | 0.25 | nm |
| `delp` | Peptide distance from the interface | 0.40 | nm |
| `r1` | Hydrated monovalent-ion radius | 0.34 | nm |
| `r2` | Hydrated divalent-ion radius | 0.43 | nm |
| `v1` | Monovalent-ion volume | \((4/3)\pi r_1^3\) | nm³ |
| `v2` | Divalent-ion volume | \((4/3)\pi r_2^3\) | nm³ |
| `esp` | Shape parameter | \(25/(4\pi)\) | dimensionless |


## LPS-Brush Parameters

| Code symbol | Meaning | Active value | Unit or definition |
|---|---|---:|---|
| `S` | Number of lattice sites occupied by one brush chain | 4 | sites |
| `nr` | Wild-type O-antigen repeat units | 15 | repeat units |
| `alpha` | Brush-scaling exponent | \(3/5\) | dimensionless |
| `db` | Monosaccharide diameter | 0.85 | nm |
| `Nb(nr)` | Number of brush monomers | \(4n_r+12\) | monomers |

At the default `nr = 15`, the brush contains 72 monomers according to `Nb(nr)`.

## Outer-Membrane Peptide Parameters

| Parameter | Protegrin-1 | Magainin II | LL-37 |
|---|---:|---:|---:|
| Net charge, `Q` | +6 | +4 | +6 |
| Number of amino acids, `Npp` | 18 | 23 | 37 |
| Occupied interfacial sites, `Omega` | 4 | 4 | 6 |
| Hydrophobic or insertion energy, `H` | -12 \(k_\mathrm{B}T\) | -10 \(k_\mathrm{B}T\) | -6 \(k_\mathrm{B}T\) |
| Peptide-brush attraction, `EpepB` | Swept in sensitivity calculations | -0.1 \(k_\mathrm{B}T\) | -0.3 \(k_\mathrm{B}T\) |
| Free-peptide volume, `vp` | To be documented from source | 2.5 nm³ | 2.8 nm³ |
| Cylinder radius, `Rp` | Not applicable to the elliptical representation | 0.6 nm | 0.4 nm |
| Cylinder length, `Lp` | Not applicable to the elliptical representation | 2.2 nm | 5.6 nm |
| Amino-acid diameter, `dp` | 0.35 nm | 0.35 nm | 0.35 nm |

### Additional Protegrin Parameters

| Code symbol | Active value | Meaning |
|---|---:|---|
| `c` | 0.8 | Geometry |
| `b` | 0.5 | Geometry |
| `h1` | 3 | Geometry|
| `h2` | 2.5 | Geometry|
| `c_bilayer` | 0.5 | Bilayer-related coefficient|

# Cytoplasmic-Membrane Model

## Shared Physical Parameters

| Code symbol | Meaning | Active value | Unit |
|---|---|---:|---|
| `T` | Temperature | 300 | K |
| `NA` | Avogadro constant | \(6.022\times10^{23}\) | molecules/mol |
| `V` | Volume of one litre | \(10^{24}\) | nm³ |
| `eps_w` | Relative dielectric constant of water | 80 | dimensionless |
| `lB` | Bjerrum length calculated from physical constants | approximately 0.70 | nm |
| `conv_uM_to_molecules_per_nm3` | Micromolar conversion | approximately \(6.022\times10^{-7}\) | molecules/nm³ per µM |
| `conv_M_to_molecules_per_nm3` | Molar conversion | approximately 0.6022 | molecules/nm³ per M |
| `conv_mM_to_molecules_per_nm3` | Millimolar conversion | approximately \(6.022\times10^{-4}\) | molecules/nm³ per mM |
| `conv_cells_per_mL_to_Ncell` | Cells/mL to number of cells in one litre | 1000 | mL/L |

## Shared Membrane and Cell Parameters

| Code symbol | Meaning | Active value | Unit |
|---|---|---:|---|
| `a_l` | Lipid-headgroup area | 0.71 | nm² |
| `alpha` | Average anionic-lipid fraction | 0.30 | dimensionless |
| `KA` | Area-stretch modulus | 57.8 | \(k_\mathrm{B}T/\mathrm{nm}^2\) |
| `eps_l` | Relative dielectric constant of the lipid region | 2 | dimensionless |
| `h` | Image-charge separation | 0.30 | nm |
| `Delta_eps` | Dielectric contrast | \((\epsilon_w-\epsilon_l)/(\epsilon_w+\epsilon_l)\) | dimensionless |
| `A_cell` | Bacterial cell surface area | \(1.2\times10^7\) | nm² |

## Cytoplasmic-Membrane Peptide Parameters

| Parameter | Melittin | LL-37 |
|---|---:|---:|
| Net charge, `Q` | +5 | +6 |
| Number of amino acids, `N` | 26 | 37 |
| Peptide area, `Ap` | 2.4 nm² | 3.6 nm² |
| Effective radius, `Rp` | \(\sqrt{2.4/\pi}\) nm | \(\sqrt{3.6/\pi}\) nm |
| Insertion energy, `epsilon_I` | -18 \(k_\mathrm{B}T\) | -12 \(k_\mathrm{B}T\) |
| Disruption threshold, `P_L_star` | 0.020 | 0.003 |

## Derived Cytoplasmic-Membrane Quantities

The following quantities are calculated by the configuration functions rather than entered independently:

\[
\mu=\frac{a_l}{2\pi l_B\alpha}
\]

\[
R_1=R_p+\mu
\]

\[
A_1=\pi R_1^2
\]

\[
\sigma_{\max}=\frac{1}{A_p}
\]

These quantities should be recalculated automatically whenever a base peptide or membrane parameter changes.