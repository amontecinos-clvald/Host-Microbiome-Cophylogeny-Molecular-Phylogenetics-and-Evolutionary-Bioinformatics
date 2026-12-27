# Host–Microbiome Cophylogeny

### Computational Phylogenetics and Evolutionary Bioinformatics

A reproducible, modular bioinformatics workflow for assessing phylogenetic congruence between hosts and their associated microbial communities using permutation-based statistical inference, association-level diagnostics, and automated computational validation.

## Project Overview

This repository implements an integrated analytical framework for host–symbiont cophylogenetic analysis in R.

The workflow combines ParaFit and PACo to investigate global phylogenetic congruence and individual host–symbiont associations.

### Core Features

- Phylogenetic tree processing using Newick files.
- Host–symbiont association matrix processing.
- ParaFit global and association-level analyses.
- Procrustean Approach to Cophylogeny (PACo).
- Permutation-based statistical inference.
- Benjamini–Hochberg multiple-testing correction.
- PACo residual and jackknife diagnostics.
- Cross-method result integration.
- Automated computational validation.
- Reproducible synthetic data generation.
- Scientific visualization in PNG and PDF formats.

## Workflow Architecture

```mermaid
flowchart TD
    A[Host phylogenetic tree] --> D[Input processing]
    B[Symbiont phylogenetic tree] --> D
    C[Association matrix] --> D
    D --> E[ParaFit]
    D --> F[PACo]
    E --> G[Integrated results]
    F --> G
    G --> H[Computational validation]
    H --> I[Scientific visualization]
    H --> J[Structured analytical outputs]
```

## Repository Structure

```text
.
├── 06_cophylogenetic_analysis/
│   ├── parafit_analysis.R
│   ├── paco_analysis.R
│   └── integrate_cophylogenetic_results.R
├── 07_visualization/
│   └── plot_cophylogenetic_results.R
├── data/
│   └── synthetic/
├── outputs/
│   └── synthetic_demo/
├── run_synthetic_cophylogeny.R
├── .gitignore
└── README.md
```

## Computational Environment

| Software | Tested version |
|---|---|
| R | 4.5.1 |
| ape | 5.8.1 |
| paco | 0.5.0 |
| vegan | 2.7.2 |

### Installation

Install the required R packages:

```r
install.packages(c("ape", "paco", "vegan"))
```

The versions listed above correspond to the tested computational environment. Session information and package versions are exported automatically.

## Quick Start

From the repository root, execute:

```r
source("run_synthetic_cophylogeny.R")

demo <- run_synthetic_cophylogeny(
  nperm = 999L,
  seed = 2026L
)
```

Generate the scientific figures:

```r
source("07_visualization/plot_cophylogenetic_results.R")

plot_cophylogenetic_results()
```

## Synthetic Demonstration

The demonstration uses independently simulated phylogenetic trees and a reproducible binary association matrix.

| Dataset characteristic | Value |
|---|---:|
| Hosts | 15 |
| Symbionts | 20 |
| Associations | 69 |
| Connectance | 23% |
| Permutations per method | 999 |
| Random seed | 2026 |

### Global Results

| Method | Statistic | P-value |
|---|---:|---:|
| ParaFit | 3534.9076 | 0.1990 |
| PACo | 519.3408 | 0.3343 |

Neither method detected statistically significant global phylogenetic congruence in this synthetic realization.

These results illustrate workflow functionality rather than biological inference or statistical power.

## Scientific Visualizations

### 1. Cophylogenetic Tanglegram

![Cophylogenetic tanglegram](outputs/synthetic_demo/05_figures/01_cophylogenetic_tanglegram.png)

Visualization of associations between host and symbiont phylogenetic trees.

### 2. Association Matrix

![Association matrix](outputs/synthetic_demo/05_figures/02_association_matrix.png)

Binary representation of the host–symbiont interaction network.

### 3. Ranked PACo Residuals

![PACo residuals](outputs/synthetic_demo/05_figures/03_paco_ranked_residuals.png)

Association-level residuals describing the magnitude of phylogenetic mismatch.

### 4. Cross-Method Diagnostics

![Integrated diagnostics](outputs/synthetic_demo/05_figures/04_parafit_paco_comparison.png)

Descriptive comparison of PACo residuals and ParaFit adjusted association-level p-values.

## Computational Validation

| Analytical module | Passed checks | Status |
|---|---:|---|
| ParaFit | 11/11 | PASS |
| PACo | 12/12 | PASS |
| Result integration | 21/21 | PASS |
| **Total** | **44/44** | **PASS** |

All four analytical workflow stages completed successfully in the tested environment.

Four scientific figures were exported in both PNG and PDF formats.

## Technical Competencies

- Evolutionary bioinformatics
- Computational phylogenetics
- Statistical programming in R
- Multivariate statistical analysis
- Permutation-based inference
- Biological network analysis
- Scientific software development
- Automated data integrity validation
- Reproducible research
- Scientific data visualization
- Git-based version control

## Methodological Scope

This workflow operates on existing phylogenetic trees and host–symbiont association matrices. Molecular sequence alignment and phylogenetic tree reconstruction are outside its current scope.

The synthetic demonstration is designed to establish computational functionality, not to validate statistical power or demonstrate biological coevolution.

## Methodological References

Legendre, P., Desdevises, Y., & Bazin, E. (2002). A statistical test for host-parasite coevolution. Systematic Biology, 51(2), 217-234. https://doi.org/10.1080/10635150252899734

Balbuena, J. A., Miguez-Lozano, R., & Blasco-Costa, I. (2013). PACo: A novel Procrustes application to cophylogenetic analysis. PLOS ONE, 8(4), e61048. https://doi.org/10.1371/journal.pone.0061048

## Data Availability

All demonstration data are synthetic. No confidential empirical datasets or unpublished research results are included.

## Author

**Alejandro Montecinos, PhD**

Evolutionary Bioinformatics | Molecular Ecology | Computational Biology | Scientific Data Analysis
