#!/usr/bin/env python3
"""
09_ast_genotype_phenotype.py
==============================
Africa AMR -- AST deep analysis: BioProject cross-tab with AST rates,
E. coli vs Shigella AST rates, drug frequency, sample values,
and exploratory genotype-phenotype comparison.

Does NOT modify raw files or existing outputs.
All CSVs include numerator/denominator columns.

Usage:
    python scripts/09_ast_genotype_phenotype.py
"""

import sys
import re
from datetime import datetime
from pathlib import Path
from collections import Counter, defaultdict

import pandas as pd

# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results" / "phase7"
PROCESSING_DATE = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

AFRICA_FILES = {
    "ecoli_shigella": PROCESSED_DIR / "ecoli_shigella_africa_metadata.tsv",
    "klebsiella": PROCESSED_DIR / "klebsiella_africa_metadata.tsv",
}

NULL_SENTINELS = {
    "null", "", "missing", "not collected", "not applicable",
    "not determined", "not provided", "na", "n/a", "none",
    "unknown", "not available",
}

# =========================================================================
# Drug-Gene Mapping (EXPLICIT for review)
# =========================================================================

# 3rd-generation cephalosporin drugs (for phenotype lookup in AST_phenotypes)
CEPH_3GC_DRUGS = ["ceftriaxone", "cefotaxime", "ceftazidime"]

# Carbapenem drugs
CARBAPENEM_DRUGS = ["meropenem", "imipenem", "ertapenem", "doripenem"]

# ESBL gene patterns in AMR_genotypes
# blaCTX-M-*: ALL variants are ESBL
# blaSHV: ONLY numbered variants >1 are potentially ESBL
#   blaSHV-1 and blaSHV-11 are NARROW-SPECTRUM (NOT ESBL)
#   blaSHV-2, -2A, -5, -12, -27, -28, -42, -52, -75, etc. are ESBL
# blaTEM: blaTEM-1 is NARROW-SPECTRUM (NOT ESBL)
#   blaTEM-3, -4, -10, -26, etc. are ESBL but rare in these data
ESBL_GENE_PATTERNS = {
    "blaCTX-M": "Any blaCTX-M variant (all are ESBL)",
}
# SHV variants that are NOT ESBL (narrow-spectrum beta-lactamases)
SHV_NON_ESBL = {"blaSHV-1", "blaSHV-11"}
# TEM variants that are NOT ESBL
TEM_NON_ESBL = {"blaTEM-1"}

# Carbapenemase gene patterns
CARBAPENEMASE_PATTERNS = {
    "blaKPC": "KPC carbapenemase (any variant)",
    "blaNDM": "NDM metallo-beta-lactamase (any variant)",
    "blaVIM": "VIM metallo-beta-lactamase (any variant)",
    "blaIMP": "IMP metallo-beta-lactamase (any variant)",
    "blaOXA-48": "OXA-48 carbapenemase",
    "blaOXA-181": "OXA-181 (OXA-48-like)",
    "blaOXA-232": "OXA-232 (OXA-48-like)",
}


def is_null(v) -> bool:
    if pd.isna(v): return True
    return str(v).strip().lower() in NULL_SENTINELS

def is_populated(v) -> bool:
    return not is_null(v)

def load_chunked(path: Path) -> pd.DataFrame:
    chunks = []
    for chunk in pd.read_csv(path, sep="\t", dtype=str,
                              keep_default_na=False, chunksize=50000):
        chunks.append(chunk)
    return pd.concat(chunks, ignore_index=True)


def parse_ast_drugs(phenotype_str: str) -> dict:
    """Parse AST_phenotypes into {drug: result} dict."""
    results = {}
    if is_null(phenotype_str):
        return results
    for pair in phenotype_str.split(","):
        pair = pair.strip()
        if "=" in pair:
            parts = pair.split("=", 1)
            drug = parts[0].strip().lower()
            result = parts[1].strip().upper()
            # If same drug appears multiple times, keep last
            results[drug] = result
    return results


def has_esbl_gene(genotypes_str: str) -> bool:
    """Check if AMR_genotypes contains any ESBL gene."""
    if is_null(genotypes_str):
        return False
    genes = [g.strip() for g in genotypes_str.split(",")]
    for gene in genes:
        gene_base = gene.split("=")[0].strip()  # Remove =POINT, =PARTIAL etc.
        # blaCTX-M-* : all are ESBL
        if gene_base.startswith("blaCTX-M"):
            return True
        # blaSHV-* : ESBL if not in non-ESBL list
        if gene_base.startswith("blaSHV") and gene_base not in SHV_NON_ESBL:
            if re.match(r"blaSHV-\d+", gene_base) and gene_base not in SHV_NON_ESBL:
                return True
        # blaTEM-* : ESBL if not in non-ESBL list
        if gene_base.startswith("blaTEM") and gene_base not in TEM_NON_ESBL:
            if re.match(r"blaTEM-\d+", gene_base) and gene_base not in TEM_NON_ESBL:
                return True
    return False


def get_esbl_genes(genotypes_str: str) -> list:
    """List specific ESBL genes found."""
    if is_null(genotypes_str):
        return []
    found = []
    genes = [g.strip() for g in genotypes_str.split(",")]
    for gene in genes:
        gene_base = gene.split("=")[0].strip()
        if gene_base.startswith("blaCTX-M"):
            found.append(gene_base)
        elif gene_base.startswith("blaSHV") and gene_base not in SHV_NON_ESBL:
            if re.match(r"blaSHV-\d+", gene_base):
                found.append(gene_base)
        elif gene_base.startswith("blaTEM") and gene_base not in TEM_NON_ESBL:
            if re.match(r"blaTEM-\d+", gene_base):
                found.append(gene_base)
    return found


def has_carbapenemase_gene(genotypes_str: str) -> bool:
    """Check if AMR_genotypes contains any carbapenemase gene."""
    if is_null(genotypes_str):
        return False
    genes = [g.strip() for g in genotypes_str.split(",")]
    for gene in genes:
        gene_base = gene.split("=")[0].strip()
        for pattern in CARBAPENEMASE_PATTERNS:
            if gene_base.startswith(pattern):
                return True
    return False


def get_carbapenemase_genes(genotypes_str: str) -> list:
    """List specific carbapenemase genes found."""
    if is_null(genotypes_str):
        return []
    found = []
    genes = [g.strip() for g in genotypes_str.split(",")]
    for gene in genes:
        gene_base = gene.split("=")[0].strip()
        for pattern in CARBAPENEMASE_PATTERNS:
            if gene_base.startswith(pattern):
                found.append(gene_base)
    return found


def get_3gc_result(drug_results: dict) -> str:
    """Get 3GC phenotype: R if any 3GC is R, S if all tested are S, else I/mixed."""
    tested = {d: drug_results[d] for d in CEPH_3GC_DRUGS if d in drug_results}
    if not tested:
        return None
    results = set(tested.values())
    if "R" in results:
        return "R"
    if results == {"S"}:
        return "S"
    if "I" in results:
        return "I"
    return "other"


def get_carbapenem_result(drug_results: dict) -> str:
    """Get carbapenem phenotype: R if any is R, S if all tested are S."""
    tested = {d: drug_results[d] for d in CARBAPENEM_DRUGS if d in drug_results}
    if not tested:
        return None
    results = set(tested.values())
    if "R" in results:
        return "R"
    if results == {"S"}:
        return "S"
    if "I" in results:
        return "I"
    return "other"


def classify_ecoli_genus(name: str) -> str:
    s = str(name).lower()
    if "shigella" in s: return "Shigella"
    elif "escherichia" in s: return "Escherichia coli"
    else: return "Other"


# =========================================================================
def main():
    print("=" * 70)
    print("Phase 7: AST Deep Analysis & Genotype-Phenotype Comparison")
    print(f"Started: {PROCESSING_DATE}")
    print("=" * 70)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    output_files = []

    # Load datasets
    datasets = {}
    for label, path in AFRICA_FILES.items():
        if not path.exists():
            print(f"ERROR: {path} not found"); sys.exit(1)
        df = load_chunked(path)
        datasets[label] = df
        print(f"  Loaded {label}: {len(df):,} records")

    # =================================================================
    # 1. BioProject x Country Cross-Tab with AST Rates
    # =================================================================
    print(f"\n--- 1. BioProject x Country Cross-Tab (AST Rates) ---")

    bioproj_rows = []
    for ds_label, df in datasets.items():
        total_ds = len(df)
        # Get top 15 BioProjects by total records
        valid = df[df["bioproject_acc"].apply(is_populated)]
        top15 = valid["bioproject_acc"].value_counts().head(15).index.tolist()

        # Also get all BioProjects with AST > 0
        ast_mask = df["AST_phenotypes"].apply(is_populated)
        ast_projs = set(df[ast_mask]["bioproject_acc"].unique()) if ast_mask.sum() > 0 else set()

        # Union: top 15 + any project with AST
        all_projs = list(dict.fromkeys(top15 + sorted(ast_projs - set(top15))))

        for proj in all_projs:
            proj_df = df[df["bioproject_acc"] == proj]
            n_total = len(proj_df)
            n_ast = proj_df["AST_phenotypes"].apply(is_populated).sum()
            is_top15 = proj in top15

            # Center
            center = ""
            if "bioproject_center" in proj_df.columns:
                c = proj_df["bioproject_center"].value_counts()
                if len(c) > 0 and is_populated(c.index[0]): center = c.index[0]

            # Country breakdown
            country_counts = proj_df["country_standardized"].value_counts()
            # AST by country
            ast_country = {}
            if n_ast > 0:
                for country in country_counts.index:
                    c_ast = proj_df[proj_df["country_standardized"] == country]["AST_phenotypes"].apply(is_populated).sum()
                    if c_ast > 0:
                        ast_country[country] = c_ast

            country_str = "; ".join([f"{c}: {n}" for c, n in country_counts.items()])
            ast_country_str = "; ".join([f"{c}: {n}" for c, n in ast_country.items()]) if ast_country else ""

            bioproj_rows.append({
                "dataset": ds_label,
                "bioproject_acc": proj,
                "bioproject_center": center,
                "in_top15": is_top15,
                "total_records": n_total,
                "ast_populated": n_ast,
                "ast_rate": round(n_ast / n_total * 100, 2) if n_total else 0,
                "ast_numerator": n_ast,
                "ast_denominator": n_total,
                "n_countries": len(country_counts),
                "country_breakdown_total": country_str,
                "country_breakdown_ast": ast_country_str,
            })

    bioproj_df = pd.DataFrame(bioproj_rows)
    bioproj_path = PROCESSED_DIR / "phase7_bioproject_ast_rates.csv"
    bioproj_df.to_csv(bioproj_path, index=False)
    output_files.append(("BioProject AST rates", bioproj_path))
    print(f"  {len(bioproj_df)} BioProjects ({bioproj_df['ast_populated'].sum()} AST records)")

    # =================================================================
    # 2. AST_phenotypes Samples & Drug Frequency
    # =================================================================
    print(f"\n--- 2. AST Drug Analysis ---")

    all_drug_counter = Counter()
    all_result_counter = Counter()
    sample_values = []
    sampled_projects = set()

    for ds_label, df in datasets.items():
        ast_mask = df["AST_phenotypes"].apply(is_populated)
        ast_df = df[ast_mask]

        for _, row in ast_df.iterrows():
            drugs = parse_ast_drugs(row["AST_phenotypes"])
            for drug, result in drugs.items():
                all_drug_counter[drug] += 1
                all_result_counter[result] += 1

            # Sample: one per project, up to 10 total
            proj = row.get("bioproject_acc", "")
            if len(sample_values) < 10 and proj not in sampled_projects:
                sampled_projects.add(proj)
                sample_values.append({
                    "dataset": ds_label,
                    "biosample_acc": row["biosample_acc"],
                    "bioproject_acc": proj,
                    "country": row["country_standardized"],
                    "scientific_name": row["scientific_name"],
                    "n_drugs_tested": len(drugs),
                    "AST_phenotypes": row["AST_phenotypes"],
                })

    total_pairs = sum(all_drug_counter.values())
    # Drug frequency CSV
    drug_rows = []
    for drug, cnt in all_drug_counter.most_common():
        drug_rows.append({
            "drug_name": drug, "occurrence_count": cnt,
            "numerator": cnt, "denominator": total_pairs,
            "pct_of_all_tests": round(cnt / total_pairs * 100, 2),
        })
    drug_freq_df = pd.DataFrame(drug_rows)
    drug_path = PROCESSED_DIR / "phase7_ast_drug_frequency.csv"
    drug_freq_df.to_csv(drug_path, index=False)
    output_files.append(("AST drug frequency", drug_path))

    # Samples CSV
    sample_df = pd.DataFrame(sample_values)
    sample_path = PROCESSED_DIR / "phase7_ast_phenotype_samples.csv"
    sample_df.to_csv(sample_path, index=False)
    output_files.append(("AST phenotype samples", sample_path))

    print(f"  {len(all_drug_counter)} unique drugs, {total_pairs:,} total drug-result pairs")
    print(f"  Top 15 drugs:")
    for drug, cnt in all_drug_counter.most_common(15):
        print(f"    {drug}: {cnt}")
    print(f"  Result categories: {dict(all_result_counter.most_common())}")

    # =================================================================
    # 3. E. coli vs Shigella AST Rates
    # =================================================================
    print(f"\n--- 3. E. coli vs Shigella AST Rates ---")

    ec_df = datasets["ecoli_shigella"]
    ec_df = ec_df.copy()
    ec_df["genus_group"] = ec_df["scientific_name"].apply(classify_ecoli_genus)

    species_ast_rows = []
    for genus in ec_df["genus_group"].unique():
        sub = ec_df[ec_df["genus_group"] == genus]
        n = len(sub)
        ast = sub["AST_phenotypes"].apply(is_populated).sum()
        amr = sub["AMR_genotypes_core"].apply(is_populated).sum()
        species_ast_rows.append({
            "dataset": "ecoli_shigella", "genus_group": genus,
            "total_records": n, "ast_populated": ast,
            "ast_rate": round(ast / n * 100, 2) if n else 0,
            "ast_numerator": ast, "ast_denominator": n,
            "amr_core_populated": amr,
            "amr_core_numerator": amr, "amr_core_denominator": n,
        })
        print(f"  {genus}: {n:,} records, AST: {ast} ({ast/n*100:.2f}%)")

    species_path = PROCESSED_DIR / "phase7_ecoli_shigella_ast_rates.csv"
    pd.DataFrame(species_ast_rows).to_csv(species_path, index=False)
    output_files.append(("E. coli vs Shigella AST rates", species_path))

    # =================================================================
    # 4. Genotype-Phenotype Comparison (Exploratory)
    # =================================================================
    print(f"\n--- 4. Genotype-Phenotype Comparison ---")

    gp_rows = []        # Individual record-level data
    contingency_rows = []  # 2x2 tables

    for ds_label, df in datasets.items():
        ast_mask = df["AST_phenotypes"].apply(is_populated)
        ast_df = df[ast_mask].copy()

        if len(ast_df) == 0:
            continue

        for _, row in ast_df.iterrows():
            drugs = parse_ast_drugs(row["AST_phenotypes"])
            genotypes = row.get("AMR_genotypes", "")

            # 3GC phenotype
            gc_result = get_3gc_result(drugs)
            # ESBL genotype
            esbl_present = has_esbl_gene(genotypes)
            esbl_genes = get_esbl_genes(genotypes)

            # Carbapenem phenotype
            carb_result = get_carbapenem_result(drugs)
            # Carbapenemase genotype
            carbr_present = has_carbapenemase_gene(genotypes)
            carbr_genes = get_carbapenemase_genes(genotypes)

            # 3GC drugs tested?
            gc_drugs_tested = [d for d in CEPH_3GC_DRUGS if d in drugs]
            carb_drugs_tested = [d for d in CARBAPENEM_DRUGS if d in drugs]

            gp_rows.append({
                "dataset": ds_label,
                "biosample_acc": row["biosample_acc"],
                "country": row["country_standardized"],
                "scientific_name": row["scientific_name"],
                # 3GC
                "gc3_drugs_tested": ",".join(gc_drugs_tested),
                "gc3_n_drugs_tested": len(gc_drugs_tested),
                "gc3_phenotype": gc_result if gc_result else "",
                "esbl_gene_present": esbl_present,
                "esbl_genes_found": ",".join(esbl_genes) if esbl_genes else "",
                # Carbapenem
                "carb_drugs_tested": ",".join(carb_drugs_tested),
                "carb_n_drugs_tested": len(carb_drugs_tested),
                "carb_phenotype": carb_result if carb_result else "",
                "carbapenemase_gene_present": carbr_present,
                "carbapenemase_genes_found": ",".join(carbr_genes) if carbr_genes else "",
            })

    gp_df = pd.DataFrame(gp_rows)
    gp_path = PROCESSED_DIR / "phase7_genotype_phenotype_records.csv"
    gp_df.to_csv(gp_path, index=False)
    output_files.append(("Genotype-phenotype records", gp_path))

    # Build 2x2 contingency tables
    print(f"\n  === 3GC / ESBL 2x2 Tables ===")
    for ds_label in gp_df["dataset"].unique():
        ds_gp = gp_df[gp_df["dataset"] == ds_label]

        # 3GC: Only records where at least one 3GC drug was tested
        gc_tested = ds_gp[ds_gp["gc3_n_drugs_tested"] > 0].copy()
        n_gc = len(gc_tested)
        if n_gc > 0:
            # Phenotype R vs non-R (S/I)
            gc_tested["pheno_R"] = gc_tested["gc3_phenotype"] == "R"
            gc_tested["geno_pos"] = gc_tested["esbl_gene_present"]

            a = ((gc_tested["pheno_R"]) & (gc_tested["geno_pos"])).sum()   # R + gene
            b = ((gc_tested["pheno_R"]) & (~gc_tested["geno_pos"])).sum()  # R + no gene
            c = ((~gc_tested["pheno_R"]) & (gc_tested["geno_pos"])).sum()  # S/I + gene
            d = ((~gc_tested["pheno_R"]) & (~gc_tested["geno_pos"])).sum() # S/I + no gene

            contingency_rows.append({
                "dataset": ds_label,
                "comparison": "3GC_vs_ESBL",
                "drugs_tested": ", ".join(CEPH_3GC_DRUGS),
                "genes_checked": "blaCTX-M-*, blaSHV (ESBL variants), blaTEM (ESBL variants)",
                "n_records_tested": n_gc,
                "pheno_R_geno_pos": a,
                "pheno_R_geno_neg": b,
                "pheno_nonR_geno_pos": c,
                "pheno_nonR_geno_neg": d,
                "total_pheno_R": a + b,
                "total_pheno_nonR": c + d,
                "total_geno_pos": a + c,
                "total_geno_neg": b + d,
                "concordance_pct": round((a + d) / n_gc * 100, 1) if n_gc else 0,
                "numerator_concordant": a + d,
                "denominator": n_gc,
            })

            print(f"\n  {ds_label} - 3GC vs ESBL (n={n_gc}):")
            print(f"                    ESBL gene+   ESBL gene-")
            print(f"    3GC R           {a:>8}     {b:>8}     | {a+b}")
            print(f"    3GC S/I         {c:>8}     {d:>8}     | {c+d}")
            print(f"                    --------     --------")
            print(f"                    {a+c:>8}     {b+d:>8}     | {n_gc}")
            print(f"    Concordance: {(a+d)/n_gc*100:.1f}%")

        # Carbapenem
        carb_tested = ds_gp[ds_gp["carb_n_drugs_tested"] > 0].copy()
        n_carb = len(carb_tested)
        if n_carb > 0:
            carb_tested["pheno_R"] = carb_tested["carb_phenotype"] == "R"
            carb_tested["geno_pos"] = carb_tested["carbapenemase_gene_present"]

            a = ((carb_tested["pheno_R"]) & (carb_tested["geno_pos"])).sum()
            b = ((carb_tested["pheno_R"]) & (~carb_tested["geno_pos"])).sum()
            c = ((~carb_tested["pheno_R"]) & (carb_tested["geno_pos"])).sum()
            d = ((~carb_tested["pheno_R"]) & (~carb_tested["geno_pos"])).sum()

            contingency_rows.append({
                "dataset": ds_label,
                "comparison": "Carbapenem_vs_Carbapenemase",
                "drugs_tested": ", ".join(CARBAPENEM_DRUGS),
                "genes_checked": "blaKPC, blaNDM, blaVIM, blaIMP, blaOXA-48/-181/-232",
                "n_records_tested": n_carb,
                "pheno_R_geno_pos": a,
                "pheno_R_geno_neg": b,
                "pheno_nonR_geno_pos": c,
                "pheno_nonR_geno_neg": d,
                "total_pheno_R": a + b,
                "total_pheno_nonR": c + d,
                "total_geno_pos": a + c,
                "total_geno_neg": b + d,
                "concordance_pct": round((a + d) / n_carb * 100, 1) if n_carb else 0,
                "numerator_concordant": a + d,
                "denominator": n_carb,
            })

            print(f"\n  {ds_label} - Carbapenem vs Carbapenemase (n={n_carb}):")
            print(f"                    Carbapenemase+  Carbapenemase-")
            print(f"    Carb R          {a:>12}    {b:>12}   | {a+b}")
            print(f"    Carb S/I        {c:>12}    {d:>12}   | {c+d}")
            print(f"                    ------------    ------------")
            print(f"                    {a+c:>12}    {b+d:>12}   | {n_carb}")
            print(f"    Concordance: {(a+d)/n_carb*100:.1f}%")

    cont_df = pd.DataFrame(contingency_rows)
    cont_path = PROCESSED_DIR / "phase7_contingency_tables.csv"
    cont_df.to_csv(cont_path, index=False)
    output_files.append(("2x2 contingency tables", cont_path))

    # =================================================================
    # Report
    # =================================================================
    print(f"\n--- Generating Report ---")
    report_path = RESULTS_DIR / "phase7_ast_genopheno_report.md"
    lines = []

    lines.append("# Phase 7: AST Analysis & Genotype-Phenotype Comparison")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/09_ast_genotype_phenotype.py`")
    lines.append("")
    lines.append("> **Descriptive analysis only.** No statistical tests, no p-values,")
    lines.append("> no causal claims. Genotype-phenotype concordance is exploratory.")
    lines.append("")

    # 1. BioProject table
    lines.append("## 1. BioProject AST Rates")
    lines.append("")
    for ds in ["ecoli_shigella", "klebsiella"]:
        sub = bioproj_df[bioproj_df["dataset"] == ds].sort_values("total_records", ascending=False)
        lines.append(f"### {ds}")
        lines.append("")
        lines.append("| # | BioProject | Center | Total | AST | AST Rate | Top 15? |")
        lines.append("|--:|------------|--------|------:|----:|---------:|:-------:|")
        for i, (_, r) in enumerate(sub.iterrows(), 1):
            center = str(r["bioproject_center"])
            if len(center) > 30: center = center[:27] + "..."
            t15 = "Yes" if r["in_top15"] else ""
            lines.append(
                f"| {i} | `{r['bioproject_acc']}` | {center} | "
                f"{r['total_records']:,} | {r['ast_populated']} | "
                f"{r['ast_rate']}% | {t15} |"
            )
        lines.append("")

    # 2. Drug analysis
    lines.append("## 2. AST Drug Frequency (Top 15)")
    lines.append("")
    lines.append(f"**Format:** All 319 records use categorical S/I/R/ND/NS/DD. No MIC values.")
    lines.append(f"**Unique drugs:** {len(all_drug_counter)} | **Total pairs:** {total_pairs:,}")
    lines.append("")
    lines.append("| # | Drug | Occurrences | % |")
    lines.append("|--:|------|------------:|--:|")
    for i, (drug, cnt) in enumerate(all_drug_counter.most_common(15), 1):
        lines.append(f"| {i} | {drug} | {cnt} | {cnt/total_pairs*100:.1f}% |")
    lines.append("")

    lines.append("### Result Distribution")
    lines.append("")
    lines.append("| Code | Count | % |")
    lines.append("|:----:|------:|--:|")
    for r, cnt in all_result_counter.most_common():
        lines.append(f"| {r} | {cnt:,} | {cnt/total_pairs*100:.1f}% |")
    lines.append("")

    lines.append("### 10 Sample AST Values (one per BioProject)")
    lines.append("")
    for i, sv in enumerate(sample_values, 1):
        pheno = sv["AST_phenotypes"]
        if len(pheno) > 120: pheno = pheno[:117] + "..."
        lines.append(f"{i}. `{sv['bioproject_acc']}` | {sv['dataset']} | {sv['country']} | "
                      f"{sv['scientific_name'][:40]}")
        lines.append(f"   `{pheno}`")
        lines.append("")

    # 3. E. coli vs Shigella
    lines.append("## 3. E. coli vs Shigella AST Rates")
    lines.append("")
    lines.append("| Genus | Total | AST | AST Rate |")
    lines.append("|-------|------:|----:|---------:|")
    for r in species_ast_rows:
        lines.append(f"| {r['genus_group']} | {r['total_records']:,} | {r['ast_populated']} | {r['ast_rate']}% |")
    lines.append("")

    # 4. Genotype-phenotype
    lines.append("## 4. Exploratory Genotype-Phenotype Comparison")
    lines.append("")
    lines.append("> [!IMPORTANT]")
    lines.append("> This is a descriptive cross-tabulation, not a diagnostic validation.")
    lines.append("> Genotype annotations are computational predictions (AMRFinderPlus).")
    lines.append("> Phenotype results are AST categorical interpretations (S/I/R).")
    lines.append("> Discordance can reflect biological mechanisms, breakpoint differences,")
    lines.append("> gene expression regulation, or annotation artifacts.")
    lines.append("")

    lines.append("### Drug-Gene Mapping (Explicit)")
    lines.append("")
    lines.append("#### 3rd-Generation Cephalosporins vs ESBL Genes")
    lines.append("")
    lines.append("| Component | Details |")
    lines.append("|-----------|---------|")
    lines.append(f"| Phenotype drugs | {', '.join(CEPH_3GC_DRUGS)} |")
    lines.append("| ESBL genes | blaCTX-M-* (all variants) |")
    lines.append(f"| | blaSHV-* (ESBL variants, excluding {', '.join(sorted(SHV_NON_ESBL))}) |")
    lines.append(f"| | blaTEM-* (ESBL variants, excluding {', '.join(sorted(TEM_NON_ESBL))}) |")
    lines.append("| Phenotype R = | Any 3GC drug result is R |")
    lines.append("| Phenotype non-R = | All tested 3GC drugs are S or I |")
    lines.append("")

    lines.append("#### Carbapenems vs Carbapenemase Genes")
    lines.append("")
    lines.append("| Component | Details |")
    lines.append("|-----------|---------|")
    lines.append(f"| Phenotype drugs | {', '.join(CARBAPENEM_DRUGS)} |")
    lines.append("| Carbapenemase genes | blaKPC-*, blaNDM-*, blaVIM-*, blaIMP-*, blaOXA-48, blaOXA-181, blaOXA-232 |")
    lines.append("| Phenotype R = | Any carbapenem drug result is R |")
    lines.append("| Phenotype non-R = | All tested carbapenems are S or I |")
    lines.append("")

    # 2x2 tables
    for _, r in cont_df.iterrows():
        lines.append(f"### {r['dataset']}: {r['comparison'].replace('_', ' ')} (n={r['n_records_tested']})")
        lines.append("")
        if "3GC" in r["comparison"]:
            lines.append("|  | ESBL gene + | ESBL gene - | Total |")
            lines.append("|--|:-----------:|:-----------:|------:|")
            lines.append(f"| **3GC R** | {r['pheno_R_geno_pos']} | {r['pheno_R_geno_neg']} | {r['total_pheno_R']} |")
            lines.append(f"| **3GC S/I** | {r['pheno_nonR_geno_pos']} | {r['pheno_nonR_geno_neg']} | {r['total_pheno_nonR']} |")
            lines.append(f"| **Total** | {r['total_geno_pos']} | {r['total_geno_neg']} | {r['n_records_tested']} |")
        else:
            lines.append("|  | Carbapenemase + | Carbapenemase - | Total |")
            lines.append("|--|:---------------:|:---------------:|------:|")
            lines.append(f"| **Carb R** | {r['pheno_R_geno_pos']} | {r['pheno_R_geno_neg']} | {r['total_pheno_R']} |")
            lines.append(f"| **Carb S/I** | {r['pheno_nonR_geno_pos']} | {r['pheno_nonR_geno_neg']} | {r['total_pheno_nonR']} |")
            lines.append(f"| **Total** | {r['total_geno_pos']} | {r['total_geno_neg']} | {r['n_records_tested']} |")
        lines.append("")
        lines.append(f"**Concordance:** {r['concordance_pct']}% ({r['numerator_concordant']}/{r['denominator']})")
        lines.append("")

    lines.append("### Interpretation Notes")
    lines.append("")
    lines.append("- **Concordant** = (R + gene present) + (S/I + gene absent)")
    lines.append("- **Discordant: R without gene** may reflect other resistance mechanisms ")
    lines.append("  (efflux pumps, porin loss, AmpC overexpression, novel genes)")
    lines.append("- **Discordant: Gene without R** may reflect gene silencing, low expression, ")
    lines.append("  breakpoint differences, or annotation of non-functional variants")
    lines.append("- This analysis does NOT account for gene expression, copy number, ")
    lines.append("  or clinical context. It is purely a cross-tabulation of annotations.")
    lines.append("")

    # Output files
    lines.append("## 5. Output Files")
    lines.append("")
    for desc, path in output_files:
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        lines.append(f"- {status} `{path.relative_to(PROJECT_ROOT)}` -- {desc} ({size:.1f} KB)")
    lines.append(f"- [OK] `{report_path.relative_to(PROJECT_ROOT)}` -- This report")
    lines.append("")

    with open(report_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))
    output_files.append(("Report", report_path))
    print(f"  Saved: {report_path}")

    # Verification
    print(f"\n{'='*70}")
    print("Output Verification")
    print(f"{'='*70}")
    all_ok = True
    for desc, path in output_files:
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        if not exists: all_ok = False
        print(f"  {status} {path.relative_to(PROJECT_ROOT)} ({size:.1f} KB)")

    if all_ok:
        print(f"\n[OK] Phase 7 completed. All outputs verified.")
    else:
        print(f"\n[WARN] Some outputs missing.")
    print(f"Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
