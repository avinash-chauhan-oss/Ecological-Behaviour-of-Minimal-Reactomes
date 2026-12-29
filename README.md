# Ecological Behaviour of Minimal Reactomes

This repository contains the computational pipeline and analysis scripts for evaluating the ecological behaviour, extinction events, and pairwise community dynamics of 52 gut microbiome models from the AGORA2 database under strictly defined dietary conditions.

> **Note:** this is the first version of the pipeline. The current version, with several corrections, is [Ecological-Behaviour-Modified-Pipeline](https://github.com/avinash-chauhan-oss/Ecological-Behaviour-Modified-Pipeline). The plots and results here come from the first version and have not been updated.

## Overview
The goal of this project is to extract **Minimal Reactomes** (MRMs) from wild-type (WT) genomic models and evaluate the "Cost of Streamlining". Specifically, it models how genome reduction impacts ecological stability and inter-species coexistence across various Virtual Metabolic Human (VMH) diets.

**Note:** This version does not add any nutrients to rescue an organism. If a model cannot grow on the simulated diet, it is recorded as not viable.

## Repository Structure

```text
Ecological-Behaviour-of-Minimal-Reactomes/
├── plots/                                       # 32 PNG interaction and growth visualisations
├── results/
│   ├── minReactModels_WideSummary.csv           # Growth & structural data for 52 monoculture WT and MRM models across diets
│   └── Community_Results_Wide_52Models.csv      # Coexistence tracking for 1,326 pairwise WT and MRM communities
├── scripts/
│   ├── pipeline/
│   │   ├── applyDiet.m                          # Strictly enforces VMH dietary boundaries on models
│   │   ├── Minimal_Reactomes.m                  # Identifies extinctions and extracts Minimal Reactomes (MILP/L0-norm)
│   │   └── Pairwise_Community.m                 # Assembles 1,326 WT & MRM combinations to analyse coexistence
│   └── visualization/
│       └── Plot1.m - Plot7.m                    # MATLAB scripts for generating comparative visualisations (Jaccard similarity, growth densities, etc.)
├── LICENSE
└── README.md
```

## Core Methodology
1. **Diet Application (`applyDiet.m`):** Imposes strict bounds based on specific human diets. No extra nutrients are added.
2. **Genome Reduction (`Minimal_Reactomes.m`):** Evaluates wild-type viability. If viable, it utilises Mixed-Integer Linear Programming (MILP) to extract the absolute minimal functional genome (Minimal Reactome). Extinctions are properly captured as `NaN`.
3. **Community Assembly (`Pairwise_Community.m`):** Tests 1,326 combinatorial pairs. It uses a 10:1 ratio constraint so that one organism cannot take all the resources in the linear program. The current version no longer uses this constraint.

To run the scripts, first change `base_dir` at the top of each one to the folder that holds your AGORA2 models.

## Author
**Avinash Chauhan**
GitHub: [@avinash-chauhan-oss](https://github.com/avinash-chauhan-oss)

## License
MIT, see [LICENSE](LICENSE).
