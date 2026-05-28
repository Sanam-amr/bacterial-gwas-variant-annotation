import os
import pandas as pd

print("==================================================")
print("STAGE 4: AUTOMATED FUNCTIONAL VARIANT ANNOTATION")
print("==================================================")

results_path = "../results/gwas_statistical_summary.csv"
output_dir = "../results"

if not os.path.exists(results_path):
    raise FileNotFoundError("Statistical summaries missing! Please execute Stage 2 and 3 first.")

df = pd.read_csv(results_path)

# Dictionary representing an E. coli genomic reference feature index library
# In a full-scale pipeline, this maps directly to an NCBI GFF3/GTF structural database file
genomic_reference_library = {
    520: {"Gene_Symbol": "gyrA", "Product": "DNA gyrase subunit A", "Functional_Mechanism": "Fluoroquinolone target-site resistance mutation locus"},
    310: {"Gene_Symbol": "ompF", "Product": "Outer membrane porin F", "Functional_Mechanism": "Nonspecific outer membrane permeability restriction"},
    238: {"Gene_Symbol": "blaTEM", "Product": "Beta-lactamase TEM-1", "Functional_Mechanism": "Enzymatic beta-lactam core hydrolysis"}
}

significance_threshold = 4.30
significant_markers = df[df["Negative_Log_P"] >= significance_threshold]

print(f"Filtering variants against alpha significance thresholds...")
print(f"Discovered {len(significant_markers)} genetic markers crossing the threshold line.")

annotated_records = []

for _, row in significant_markers.iterrows():
    pos = int(row["Chromosome_Position"])
    
    # Check if the variant position is cataloged in the reference library
    if pos in genomic_reference_library:
        ref_info = genomic_reference_library[pos]
        record = {
            "Locus_ID": row["Locus_ID"],
            "Chromosome_Position": pos,
            "P_Value": row["P_Value"],
            "Negative_Log_P": row["Negative_Log_P"],
            "Associated_Gene": ref_info["Gene_Symbol"],
            "Protein_Product": ref_info["Product"],
            "Molecular_Mechanism": ref_info["Functional_Mechanism"]
        }
        annotated_records.append(record)

# Export functional annotations asset
annotation_df = pd.DataFrame(annotated_records)
annotation_output_path = f"{output_dir}/gwas_functional_annotations.csv"
annotation_df.to_csv(annotation_output_path, index=False)

print(f"\n--- Automated Functional Annotation Diagnostic Log ---")
print(annotation_df.to_string(index=False))
print("-" * 75)
print(f"Success! Functional variant screening asset compiled at: {annotation_output_path}")
print("Bacterial GWAS Variant Annotation Pipeline Execution Complete.")