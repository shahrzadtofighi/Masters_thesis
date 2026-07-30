# Physical Basis of the Membrane-Perturbing Activity of Antimicrobial Peptides in Bacterial Outer and Inner Membranes

MATLAB code and supporting files for the MSc thesis of **Shahrzad Tofighi**, completed at the **University of Waterloo** in 2026.

## Overview

This repository contains the computational models, numerical calculations, and figure-generation scripts used in the thesis.

The research examines how antimicrobial peptide properties, ionic conditions, and bacterial cell density affect the predicted minimum inhibitory concentration at the two principal membrane barriers of Gram-negative bacteria.

The repository contains three computational components:

1. **Outer-membrane model:** calculations describing antimicrobial peptide interactions with the lipopolysaccharide-containing outer membrane.
2. **Cytoplasmic-membrane model:** calculations describing surface-bound and inserted peptides at the cytoplasmic membrane.
3. **Model-experiment comparison:** comparison of LL-37 model predictions with experimental whole-cell MIC measurements.

Detailed descriptions of the models, assumptions, and theoretical framework are provided in the thesis and associated publications.

## Repository Structure

```text
src/
├── outer_membrane/
│   ├── protegrin/
│   └── magainin_ll37/
└── cytoplasmic_membrane/

scripts/
├── chapter2/
│   ├── protegrin/
│   └── magainin_ll37/
├── chapter3/
└── chapter4/

data/       Experimental and derived numerical data
results/    Reference and newly generated outputs
docs/       Figure mapping, parameters, and reproducibility documentation
```

The Protegrin outer-membrane model is kept separate from the Magainin II and LL-37 model because it uses a different peptide geometry. Each set of scripts should therefore be used with its corresponding model functions.

## Thesis Results Covered

| Thesis section | Computational results | Location |
|---|---|---|
| Chapter 2: Outer-Membrane Model | Figures 2.1–2.6 | `scripts/chapter2/` |
| Chapter 3: Cytoplasmic-Membrane Model | Figures 3.2–3.6 | `scripts/chapter3/` |
| Chapter 4: Model-Experiment Comparison | Figures 4.1–4.2 | `scripts/chapter4/` |


Reference PDF versions of the submitted thesis figures will be stored under `results/reference/`. Outputs produced by the MATLAB scripts will be stored separately under `results/generated/`.

## Software Requirements

The calculations described in the thesis were developed using:

- MATLAB R2025a
- MATLAB Optimization Toolbox for constrained minimization using `fmincon`

Additional information about MATLAB versions and numerical settings will be documented as the code is validated.

## Data Availability

The experimental LL-37 MIC measurements used in Chapter 4 were provided by the laboratory of Professor Sattar Taheri-Araghi.

Only experimental data authorized for public release will be included in `data/experimental/`. Derived numerical data produced by the models will be stored separately in `data/derived/` or generated through the MATLAB scripts.

## Citation

Citation information is provided through the repository's `CITATION.cff` file. 

## Acknowledgements

This research was completed under the supervision of Professor Bae-Yeun Ha at the University of Waterloo.

The theoretical framework builds on previously published paper cited in the thesis.

Experimental LL-37 measurements used for the model comparison were provided by the laboratory of Professor Sattar Taheri-Araghi.

## License

A software license will be added after code ownership and redistribution permissions have been confirmed.

Until a license is added, the repository contents may be viewed and cited but should not be redistributed or reused without permission.

## Author

**Shahrzad Tofighi**  
MSc Physics, University of Waterloo