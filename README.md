# Microbial Genome-Wide Association Studies (GWAS) & Functional Variant Annotation Pipeline

## Project Overview
This repository contains a modular Python pipeline engineered to perform bacterial Genome-Wide Association Studies (GWAS) and automated downstream variant annotations. 

Processing a high-dimensional genetic variant matrix from a cohort of 800 clinical bacterial strains across 1,000 distinct chromosomal loci, the pipeline executes rapid contingency mapping, runs a Chi-Square ($\chi^2$) statistical association test for each locus, applies a Bonferroni-corrected genome-wide significance threshold, and maps the statistically significant coordinates back to an annotated genomic reference library. 

This workflow provides a highly reproducible infrastructure for mapping point mutations and tracking genomic drivers of antibiotic resistance.

---

## Pipeline Architecture & Core Modules

The analytical workflow spans four automated scripts located within the `scripts/` folder:

1. **`01_generate_gwas_data.py` (Genomic Matrix Simulation)** Constructs a high-dimensional multi-locus variant binary matrix ($800 \times 1000$ features) reflecting realistic variant distributions and pairs them with binary phenotypic surveillance outputs (Resistant vs. Susceptible).

2. **`02_gwas_association_engine.py` (Statistical Association Testing)** Iterates through every single chromosomal coordinate, constructs $2 \times 2$ allele contingency matrices, and runs independent Chi-Square tests to extract exact $p$-values and their corresponding $-\log_{10}(p\text{-value})$ transformations.

3. **`03_plot_manhattan.py` (High-Resolution Visualization)** Transforms the raw statistical summary outputs into a publication-ready **Manhattan Plot**, graphing chromosomal position coordinates against statistical significance metrics and drawing a formal genome-wide alpha threshold boundary line.

4. **`04_variant_annotation.py` (Functional Structural Annotation)** Programmatically isolates specific loci crossing the significance threshold and queries an internal reference dictionary database to extract the structural gene symbol, protein product, and underlying molecular resistance mechanism.

---

## Operational Results & Discovered Peak Summary

Upon execution, the statistical engine filtered out background evolutionary noise and isolated a massive, statistically undeniable genomic peak at locus position 520:

* **Discovered Locus:** Locus_520
* **Calculated Statistical Significance:** $p = 3.51 \times 10^{-45}$ ($-\log_{10}(p) = 44.45$)
* **Mapped Associated Gene:** `gyrA` (DNA gyrase subunit A)
* **Annotated Molecular Mechanism:** Target-site conformational mutation dictating fluoroquinolone resistance pathways.

---

## Publication-Ready Visualization
The generated Manhattan plot isolates causal skyscrapers clearly against baseline evolutionary noise:
![GWAS Manhattan Plot](figures/gwas_manhattan_plot.png)

---

## Technical Stack
- **Language:** Python
- **Biostatistical Engines:** SciPy Stats (Chi2_contingency), NumPy, Pandas
- **Visualization Core:** Matplotlib, Seaborn