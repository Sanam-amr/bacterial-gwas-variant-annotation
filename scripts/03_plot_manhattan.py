import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

print("==================================================")
print("STAGE 3: GENERATING GENOMIC MANHATTAN PLOT")
print("==================================================")

results_path = "../results/gwas_statistical_summary.csv"
figures_dir = "../figures"
os.makedirs(figures_dir, exist_ok=True)

if not os.path.exists(results_path):
    raise FileNotFoundError("Statistical results missing! Please run Stage 2 first.")

df = pd.read_csv(results_path)

# Establish a rigorous genome-wide significance threshold (Bonferroni correction simulation)
# alpha = 0.05 / 1000 independent tests -> -log10(alpha) = 4.30
significance_threshold = 4.30

plt.figure(figsize=(14, 7))

# Plot non-significant baseline noise markers in grey, and peaks crossing the threshold in crimson
colors = np.where(df["Negative_Log_P"] >= significance_threshold, "crimson", "slategrey")

plt.scatter(
    df["Chromosome_Position"], 
    df["Negative_Log_P"], 
    c=colors, 
    alpha=0.75, 
    s=np.where(df["Negative_Log_P"] >= significance_threshold, 80, 20),
    edgecolors='black',
    linewidths=0.3
)

# Draw the standard genome-wide significance threshold line
plt.axhline(y=significance_threshold, color="darkred", linestyle="--", linewidth=1.5, label="Genome-Wide Significance (p < 5e-5)")

# Annotate the primary causal skyscraper peak (Locus_520)
causal_peak = df[df["Locus_ID"] == "Locus_520"].iloc[0]
plt.annotate(
    "Locus_520 (Potential Causal Variant)",
    xy=(causal_peak["Chromosome_Position"], causal_peak["Negative_Log_P"]),
    xytext=(causal_peak["Chromosome_Position"] - 180, causal_peak["Negative_Log_P"] - 5),
    arrowprops=dict(facecolor='black', shrink=0.08, width=1, headwidth=6),
    fontweight="bold",
    fontsize=10,
    bbox=dict(boxstyle="round,pad=0.3", fc="yellow", alpha=0.5)
)

plt.title("Bacterial Genome-Wide Association Study (GWAS) Manhattan Plot", fontsize=14, fontweight="bold", pad=15)
plt.xlabel("Bacterial Chromosomal Coordinate (Locus Position Index)", fontsize=11)
plt.ylabel(r"$-\log_{10}(p\text{-value})$ (Association Significance)", fontsize=11)
plt.ylim(-2, max(df["Negative_Log_P"]) + 5)
plt.grid(axis='y', linestyle=":", alpha=0.6)
plt.legend(loc="upper left")
plt.tight_layout()

output_fig = f"{figures_dir}/gwas_manhattan_plot.png"
plt.savefig(output_fig, dpi=300)
plt.close()

print(f"Success! Publication-grade Manhattan plot exported to: {output_fig}")