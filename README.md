# Masters_thesis
# Physical Basis of the Membrane-Perturbing Activity of Antimicrobial Peptides in Bacterial Outer and Inner Membranes

MATLAB code and supporting files for the MSc thesis of **Shahrzad Tofighi**, completed at the **University of Waterloo** in 2026.

> **Repository status:** The reproducibility package is currently being organized and validated.

## Overview

This repository contains the computational models, numerical calculations, and figure-generation scripts used in the thesis.

The research examines how antimicrobial peptide properties, ionic conditions, and bacterial cell density affect the predicted minimum inhibitory concentration at the two principal membrane barriers of Gram-negative bacteria.

The repository covers three computational components:

1. **Outer-membrane model:** peptide binding at the charged lipopolysaccharide interface and within the LPS brush.
2. **Cytoplasmic-membrane model:** surface-bound and inserted peptide populations in an anionic phospholipid membrane.
3. **Model-experiment comparison:** comparison of LL-37 predictions with experimental whole-cell MIC measurements.

## Repository Structure

```text
src/        Reusable model and numerical functions
scripts/    Scripts associated with thesis chapters, figures, and tables
data/       Experimental and derived numerical data
results/    Reference and newly generated outputs
docs/       Figure mapping, parameters, and reproducibility documentation
tests/      Numerical and consistency tests
```

The top-level `startup.m` file configures the required MATLAB paths. The final `reproduce_all.m` workflow will reproduce the computational thesis results after all scripts have been validated.

## Thesis Results Covered

| Thesis section | Reproduction target | Location |
|---|---|---|
| Chapter 2: Outer Membrane Model | Figures 2.1-2.6 | `scripts/chapter2/` |
| Chapter 3: Cytoplasmic Membrane Model | Figures 3.2-3.6 | `scripts/chapter3/` |
| Chapter 4: Model-Experiment Comparison | Figures 4.1-4.2 | `scripts/chapter4/` |
| Chapter 4: Numerical Results | Tables 4.1-4.2 | `scripts/chapter4/` |

Conceptual and literature-based figures that were not generated computationally are not treated as reproduction targets.

## Software Requirements

The calculations described in the thesis were developed using:

- MATLAB R2025a
- MATLAB Optimization Toolbox for constrained minimization with `fmincon`

The final tested MATLAB version and any additional dependencies will be documented after validation.

## Reproducing the Results

After the repository assembly and validation are complete, the intended MATLAB workflow will be:

```matlab
startup
reproduce_all
```

Individual figures and tables will also be reproducible using the corresponding entry points under `scripts/`.

## Data Availability

The experimental LL-37 MIC measurements used in Chapter 4 were provided by the laboratory of Professor Sattar Taheri-Araghi. Only data authorized for public release will be included in `data/experimental/`.

Derived numerical data produced by the models will be stored separately in `data/derived/` or generated through the reproduction scripts.

## Citation

Citation information will be provided through the repository's `CITATION.cff` file. A versioned archival citation and DOI may be added when the validated thesis release is published.

## Acknowledgements

This research was completed under the supervision of Professor Bae-Yeun Ha at the University of Waterloo. The theoretical framework builds on previously published membrane-selectivity and LPS-brush models cited in the thesis.

Experimental LL-37 measurements used for the model comparison were provided by the laboratory of Professor Sattar Taheri-Araghi.

## License

A software license will be added before the first public release after code ownership and redistribution permissions have been confirmed.

## Author

**Shahrzad Tofighi**  
MSc Physics, University of Waterloo  