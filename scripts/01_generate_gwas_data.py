import os
import numpy as np
import pandas as pd

print("==================================================")
print("STAGE 1: GENERATING GENOMIC GWAS VARIANT MATRIX")
print("==================================================")

output_dir = "../data"
os.makedirs(output_dir, exist_ok=True)
output_path = f"{output_dir}/raw_gwas_variants.csv"

np.random.seed(101)
n_strains = 800
n_loci = 1000  # Genomic positions evaluated across the chromosome

print(f"Simulating genomic variant profiles for {n_strains} bacterial cohorts...")

# 1. Generate binary variant matrix (0 = Wild Type, 1 = Mutant Allele)
variant_data = np.random.choice([0, 1], size=(n_strains, n_loci), p=[0.75, 0.25])

# 2. Embed an explicit clinical causal mutation at locus 520 (e.g., topoisomerase target shift)
# Strains carrying this specific mutation will have a 90% probability of being resistant
phenotypes = []
for strain in range(n_strains):
    if variant_data[strain, 520] == 1:
        phenotypes.append(np.random.choice([1, 0], p=[0.90, 0.10]))
    else:
        phenotypes.append(np.random.choice([1, 0], p=[0.35, 0.65]))

# 3. Structure into a clean DataFrame
col_names = [f"Locus_{i}" for i in range(n_loci)]
df = pd.DataFrame(variant_data, columns=col_names)
df.insert(0, "Strain_ID", [f"Strain_{i+1:03d}" for i in range(n_strains)])
df["AMR_Phenotype"] = phenotypes

df.to_csv(output_path, index=False)
print(f"Success! High-dimensional variant dataset written to: {output_path}")
print(f"  * Dataset shape: {df.shape[0]} rows (strains) x {df.shape[1]} columns (metadata + features)")