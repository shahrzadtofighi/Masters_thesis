# Thesis Figure and Table Map

This document connects the computational results presented in the thesis to the MATLAB files currently included in the repository.

Data-generation and plotting steps are stored as separate MATLAB scripts in some cases. The filenames below reflect the current repository organization.

## Chapter 2: Outer-Membrane Model

### Protegrin-1 calculations

The Protegrin-1 calculations use a separate set of model functions because of the different peptide geometry.

| Item | Description | Current MATLAB files | Reference output |
|---|---|---|---|
| Figure 2.1 | Sensitivity of Protegrin-1 binding to peptide-brush attraction | [`Figure1.m`](../scripts/chapter2/protegrin/Figure1.m), [`Figure1Plots.m`](../scripts/chapter2/protegrin/Figure1Plots.m) | `results/reference/chapter2/figure_2_1.pdf` |
| Figure 2.2 | Sensitivity of Protegrin-1 ternary adsorption to peptide-brush attraction | [`Figure1.m`](../scripts/chapter2/protegrin/Figure1.m), [`Figure2Plot.m`](../scripts/chapter2/protegrin/Figure2Plot.m) | `results/reference/chapter2/figure_2_2.pdf` |

Additional Protegrin-1 charge-sensitivity calculations are provided in [`QSensitivity.m`](../scripts/chapter2/protegrin/QSensitivity.m) and [`QSensitivityPlot.m`](../scripts/chapter2/protegrin/QSensitivityPlot.m).

### Magainin II and LL-37 calculations

| Item | Description | Current MATLAB files | Reference output |
|---|---|---|---|
| Figure 2.3 | Interfacial peptide coverage as a function of peptide concentration | [`Fig1.m`](../scripts/chapter2/magainin_ll37/Fig1.m), [`Fig1Plot.m`](../scripts/chapter2/magainin_ll37/Fig1Plot.m) | `results/reference/chapter2/figure_2_3.pdf` |
| Figure 2.4 | Effect of divalent-cation concentration on predicted MIC | [`Fig2.m`](../scripts/chapter2/magainin_ll37/Fig2.m), [`Fig2Plot.m`](../scripts/chapter2/magainin_ll37/Fig2Plot.m) | `results/reference/chapter2/figure_2_4.pdf` |
| Figure 2.5 | Effect of monovalent-cation concentration on predicted MIC | [`Fig3.m`](../scripts/chapter2/magainin_ll37/Fig3.m), [`Fig3PlotLinear.m`](../scripts/chapter2/magainin_ll37/Fig3PlotLinear.m), [`Fig3Plotlog.m`](../scripts/chapter2/magainin_ll37/Fig3Plotlog.m) | `results/reference/chapter2/figure_2_5.pdf` |
| Figure 2.6 | Effect of bacterial cell density on predicted MIC | [`Fig4.m`](../scripts/chapter2/magainin_ll37/Fig4.m) | `results/reference/chapter2/figure_2_6.pdf` |

## Chapter 3: Cytoplasmic-Membrane Model

| Item | Description | Current MATLAB files | Reference output |
|---|---|---|---|
| Figure 3.2 | Equilibrium peptide binding and binding-mode partitioning | [`Fig1.m`](../scripts/chapter3/Fig1.m), [`Fig1LL37.m`](../scripts/chapter3/Fig1LL37.m), [`Fig1Plot.m`](../scripts/chapter3/Fig1Plot.m) | `results/reference/chapter3/figure_3_2.pdf` |
| Figure 3.3 | Effect of divalent-ion concentration on predicted MIC | [`Fig2.m`](../scripts/chapter3/Fig2.m), [`Fig2Melittin.m`](../scripts/chapter3/Fig2Melittin.m), [`Fig2LL37.m`](../scripts/chapter3/Fig2LL37.m), [`Fig2Plot.m`](../scripts/chapter3/Fig2Plot.m) | `results/reference/chapter3/figure_3_3.pdf` |
| Figure 3.4 | Effect of binding-mode simplification on predicted MIC | [`Fig2Melittin.m`](../scripts/chapter3/Fig2Melittin.m), [`Fig2LL37.m`](../scripts/chapter3/Fig2LL37.m); final plotting file to be confirmed | `results/reference/chapter3/figure_3_4.pdf` |
| Figure 3.5 | Effect of monovalent-ion concentration on predicted MIC | [`Fig3Melittin.m`](../scripts/chapter3/Fig3Melittin.m), [`Fig3LL37.m`](../scripts/chapter3/Fig3LL37.m), [`Fig3Plot.m`](../scripts/chapter3/Fig3Plot.m) | `results/reference/chapter3/figure_3_5.pdf` |
| Figure 3.6 | Effect of bacterial cell density on predicted MIC | [`Fig4.m`](../scripts/chapter3/Fig4.m) | `results/reference/chapter3/figure_3_6.pdf` |

Figure 3.1 is a conceptual comparison of the membrane models and is not a computational reproduction target.

## Chapter 4: Model–Experiment Comparison

| Item | Description | Current MATLAB files | Reference output |
|---|---|---|---|
| Figure 4.1 | Experimental LL-37 MIC compared with the cytoplasmic-membrane model | [`CytoplasmicFigXNa.m`](../scripts/chapter4/CytoplasmicFigXNa.m), [`CytoplasmicFigXMg.m`](../scripts/chapter4/CytoplasmicFigXMg.m), [`CytoplasmicFigX.m`](../scripts/chapter4/CytoplasmicFigX.m) | `results/reference/chapter4/figure_4_1.pdf` |
| Figure 4.2 | Experimental LL-37 MIC compared with the LPS-brush model | [`LPSFigXNa.m`](../scripts/chapter4/LPSFigXNa.m), [`LPSFigXMg.m`](../scripts/chapter4/LPSFigXMg.m), [`LPSFigX.m`](../scripts/chapter4/LPSFigX.m) | `results/reference/chapter4/figure_4_2.pdf` |
| Table 4.1 | Experimental and predicted LL-37 MIC values for the sodium series | [`CytoplasmicFigXNaPlot.m`](../scripts/chapter4/CytoplasmicFigXNaPlot.m), [`LPSFigXNa.m`](../scripts/chapter4/LPSFigXNa.m) | To be added |
| Table 4.2 | Experimental and predicted LL-37 MIC values for the magnesium series | [`CytoplasmicFigXMgPlot.m`](../scripts/chapter4/CytoplasmicFigXMgPlot.m), [`LPSFigXMg.m`](../scripts/chapter4/LPSFigXMg.m) | To be added |
