import os
import pandas as pd
import numpy as np
from scipy.stats import chi2_contingency

print("==================================================")
print("STAGE 2: RUNNING BACTERIAL GWAS STATISTICAL ENGINE")
print("==================================================")

data_path = "../data/raw_gwas_variants.csv"
results_dir = "../results"
os.makedirs(results_dir, exist_ok=True)

if not os.path.exists(data_path):
    raise FileNotFoundError("Raw variant data missing! Please run Stage 1 first.")

df = pd.read_csv(data_path)
print(f"Loaded genomic variant data for {df.shape[0]} strains.")

loci_cols = [col for col in df.columns if col.startswith("Locus_")]
gwas_results = []

print("Computing individual marker association tests across the bacterial chromosome...")

for idx, locus in enumerate(loci_cols):
    # Construct a 2x2 contingency table for Chi-Square test
    # Counts of [Mutation Absent/Present] vs [Susceptible/Resistant Phenotype]
    contingency_table = pd.crosstab(df[locus], df["AMR_Phenotype"])
    
    # Handle cases where a variant might be completely invariant to avoid mathematical division errors
    if contingency_table.shape == (2, 2):
        chi2, p_val, _, _ = chi2_contingency(contingency_table)
    else:
        p_val = 1.0  # No variation means no statistical association
        
    # Prevent negative infinity calculations if a p-value rounds completely to 0
    p_val = max(p_val, 1e-300)
    log_p = -np.log10(p_val)
    
    gwas_results.append({
        "Locus_ID": locus,
        "Chromosome_Position": idx,
        "P_Value": p_val,
        "Negative_Log_P": log_p
    })

# Convert results list to DataFrame and save
results_df = pd.DataFrame(gwas_results)
results_output_path = f"{results_dir}/gwas_statistical_summary.csv"
results_df.to_csv(results_output_path, index=False)

print(f"\nGWAS Engine complete! Summary results saved to: {results_output_path}")

# Display top 3 most statistically significant variant peaks discovered
top_hits = results_df.sort_values(by="Negative_Log_P", ascending=False).head(3)
print("\n--- Top 3 Associated Resistance Loci Discovered ---")
for index, row in top_hits.iterrows():
    print(f"  * {row['Locus_ID']} (Position {int(row['Chromosome_Position'])}): p-value = {row['P_Value']:.2e} (-log10(p) = {row['Negative_Log_P']:.2f})")