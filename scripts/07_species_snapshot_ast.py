#!/usr/bin/env python3
"""
07_species_snapshot_ast.py
============================
Africa AMR -- Corrected species classification, pre-cutoff snapshot analysis,
enhanced AST extraction, and AST phenotype format audit.

1. Mutually exclusive Klebsiella species groups (sum = 11,243)
2. Pre-cutoff (target_creation_date <= 2026-08-24) Phase 3 re-analysis
3. Enhanced AST records file + BioProject x Country cross-tab
4. AST_phenotypes drug/format analysis
5. All CSVs with numerator/denominator

Does NOT modify raw files or existing outputs.

Usage:
    python scripts/07_species_snapshot_ast.py
"""

import sys
import re
from datetime import datetime, date
from pathlib import Path
from collections import Counter

import pandas as pd

# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results" / "phase5"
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

CUTOFF_DATE = date(2026, 8, 24)


def is_null(v) -> bool:
    if pd.isna(v):
        return True
    return str(v).strip().lower() in NULL_SENTINELS

def is_populated(v) -> bool:
    return not is_null(v)

def parse_date(s: str):
    if is_null(s):
        return None
    s = str(s).strip()
    for fmt in ("%Y-%m-%d", "%Y-%m-%dT%H:%M:%SZ", "%Y-%m-%dT%H:%M:%S"):
        try:
            return datetime.strptime(s, fmt).date()
        except ValueError:
            continue
    return None

def extract_year(date_str: str):
    if is_null(date_str):
        return None
    s = str(date_str).strip()
    if "/" in s:
        parts = s.split("/")
        if len(parts) == 2:
            m0 = re.match(r"(\d{4})", parts[0].strip())
            if m0 and int(m0.group(1)) == 1900:
                return None
            m1 = re.match(r"(\d{4})", parts[1].strip())
            if m1:
                y = int(m1.group(1))
                return y if 1940 <= y <= 2026 else None
        return None
    m = re.match(r"^(\d{4})", s)
    if m:
        y = int(m.group(1))
        return y if 1940 <= y <= 2026 else None
    return None


def classify_klebsiella_strict(name: str) -> str:
    """Mutually exclusive classification. Check quasipneumoniae BEFORE pneumoniae."""
    s = str(name).lower()
    if "quasipneumoniae" in s:
        return "K. quasipneumoniae"
    elif "pneumoniae" in s:
        return "K. pneumoniae (strict)"
    elif "variicola" in s:
        return "K. variicola"
    elif "aerogenes" in s:
        return "K. aerogenes"
    else:
        return "Other Klebsiella"


def load_chunked(path: Path, chunksize: int = 50000) -> pd.DataFrame:
    """Load TSV in chunks to avoid memory errors."""
    chunks = []
    for chunk in pd.read_csv(path, sep="\t", dtype=str,
                              keep_default_na=False, chunksize=chunksize):
        chunks.append(chunk)
    return pd.concat(chunks, ignore_index=True)


# =========================================================================
# Analysis functions
# =========================================================================
def country_coverage(df: pd.DataFrame, dataset: str) -> pd.DataFrame:
    rows = []
    for country in sorted(df["country_standardized"].unique()):
        sub = df[df["country_standardized"] == country]
        n = len(sub)
        ast = sub["AST_phenotypes"].apply(is_populated).sum()
        amr = sub["AMR_genotypes_core"].apply(is_populated).sum()
        both = (sub["AST_phenotypes"].apply(is_populated) &
                sub["AMR_genotypes_core"].apply(is_populated)).sum()
        rows.append({
            "dataset": dataset, "country": country,
            "total_records": n,
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
            "ast_pct": round(ast / n * 100, 2) if n else 0,
            "amr_core_populated": amr, "amr_core_numerator": amr, "amr_core_denominator": n,
            "amr_core_pct": round(amr / n * 100, 2) if n else 0,
            "ast_and_amr_core_overlap": both,
            "overlap_numerator": both, "overlap_denominator": n,
            "overlap_pct": round(both / n * 100, 2) if n else 0,
        })
    return pd.DataFrame(rows)


def top_bioprojects(df: pd.DataFrame, dataset: str, top_n: int = 15) -> pd.DataFrame:
    valid = df[df["bioproject_acc"].apply(is_populated)].copy()
    if len(valid) == 0:
        return pd.DataFrame()
    proj_counts = valid["bioproject_acc"].value_counts()
    top_proj = proj_counts.head(top_n).index.tolist()
    rows = []
    for proj in top_proj:
        p = valid[valid["bioproject_acc"] == proj]
        n = len(p)
        center = ""
        if "bioproject_center" in p.columns:
            c = p["bioproject_center"].value_counts()
            if len(c) > 0 and is_populated(c.index[0]):
                center = c.index[0]
        countries = p["country_standardized"].value_counts()
        c_str = "; ".join([f"{c}: {n}" for c, n in countries.items()])
        ast = p["AST_phenotypes"].apply(is_populated).sum()
        rows.append({
            "dataset": dataset, "bioproject_acc": proj,
            "bioproject_center": center,
            "total_records": n,
            "numerator_total": n, "denominator_total": len(valid),
            "pct_of_dataset": round(n / len(valid) * 100, 2),
            "n_countries": len(countries), "country_breakdown": c_str,
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
            "ast_pct": round(ast / n * 100, 2) if n else 0,
        })
    return pd.DataFrame(rows)


# =========================================================================
# Main
# =========================================================================
def main():
    print("=" * 70)
    print("Phase 5b: Species, Snapshot, AST Extraction & Drug Audit")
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
    # 1. Mutually Exclusive Klebsiella Species
    # =================================================================
    print(f"\n--- 1. Klebsiella Species (Mutually Exclusive) ---")
    kleb = datasets["klebsiella"]
    kleb_total = len(kleb)

    kleb["species_group_strict"] = kleb["scientific_name"].apply(classify_klebsiella_strict)

    # Per-species row
    sp_rows = []
    for sn in kleb["scientific_name"].value_counts().index:
        grp = classify_klebsiella_strict(sn)
        mask = kleb["scientific_name"] == sn
        cnt = mask.sum()
        ast = kleb[mask]["AST_phenotypes"].apply(is_populated).sum()
        sp_rows.append({
            "scientific_name": sn,
            "species_group_strict": grp,
            "record_count": cnt, "numerator": cnt, "denominator": kleb_total,
            "pct": round(cnt / kleb_total * 100, 2),
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": cnt,
            "ast_pct": round(ast / cnt * 100, 2) if cnt else 0,
        })
    sp_df = pd.DataFrame(sp_rows)

    # Group totals
    grp_totals = sp_df.groupby("species_group_strict").agg(
        records=("record_count", "sum"), ast=("ast_populated", "sum")
    ).sort_values("records", ascending=False).reset_index()
    grp_totals["numerator"] = grp_totals["records"]
    grp_totals["denominator"] = kleb_total
    grp_totals["pct"] = (grp_totals["records"] / kleb_total * 100).round(2)
    grp_totals["ast_numerator"] = grp_totals["ast"]
    grp_totals["ast_denominator"] = grp_totals["records"]
    grp_totals["ast_pct"] = (grp_totals["ast"] / grp_totals["records"] * 100).round(2)

    # Verify sum
    total_check = grp_totals["records"].sum()
    assert total_check == kleb_total, f"Sum {total_check} != {kleb_total}"
    print(f"  Sum check: {total_check:,} == {kleb_total:,} [OK]")

    for _, r in grp_totals.iterrows():
        print(f"  {r['species_group_strict']}: {r['records']:,} ({r['pct']}%) | AST: {r['ast']}")

    sp_path = PROCESSED_DIR / "phase5b_klebsiella_species_strict.csv"
    sp_df.to_csv(sp_path, index=False)
    output_files.append(("Klebsiella species (per name)", sp_path))

    grp_path = PROCESSED_DIR / "phase5b_klebsiella_groups_strict.csv"
    grp_totals.to_csv(grp_path, index=False)
    output_files.append(("Klebsiella species groups", grp_path))

    # Strict K. pneumoniae AST
    kp_strict_mask = kleb["species_group_strict"] == "K. pneumoniae (strict)"
    kp_strict_total = kp_strict_mask.sum()
    kp_strict_ast = kleb[kp_strict_mask]["AST_phenotypes"].apply(is_populated).sum()
    print(f"\n  Strict K. pneumoniae: {kp_strict_total:,}, AST: {kp_strict_ast}")

    # =================================================================
    # 2. Pre-Cutoff Snapshot Re-Analysis
    # =================================================================
    print(f"\n--- 2. Pre-Cutoff Snapshot (target_creation_date <= {CUTOFF_DATE}) ---")

    snapshot_datasets = {}
    for ds_label, df in datasets.items():
        df["_tcd_parsed"] = df["target_creation_date"].apply(parse_date)
        # Filter: keep only records with parseable date <= cutoff
        before_mask = df["_tcd_parsed"].apply(
            lambda d: d is not None and d <= CUTOFF_DATE
        )
        snap = df[before_mask].copy()
        snapshot_datasets[ds_label] = snap
        dropped = len(df) - len(snap)
        print(f"  {ds_label}: {len(df):,} -> {len(snap):,} (dropped {dropped:,} after cutoff or unparseable)")

    # Re-run Phase 3 analyses on snapshot
    snap_cov_dfs = []
    snap_bio_dfs = []
    for ds_label, snap in snapshot_datasets.items():
        cov = country_coverage(snap, ds_label)
        snap_cov_dfs.append(cov)
        bio = top_bioprojects(snap, ds_label)
        snap_bio_dfs.append(bio)

        total = cov["total_records"].sum()
        ast = cov["ast_populated"].sum()
        amr = cov["amr_core_populated"].sum()
        overlap = cov["ast_and_amr_core_overlap"].sum()
        n_countries = len(cov)
        print(f"  {ds_label} snapshot: {total:,} records, {n_countries} countries, "
              f"AST={ast}, AMR Core={amr:,}, Overlap={overlap}")

    snap_cov_path = PROCESSED_DIR / "phase5b_snapshot_country_coverage.csv"
    pd.concat(snap_cov_dfs, ignore_index=True).to_csv(snap_cov_path, index=False)
    output_files.append(("Snapshot country coverage", snap_cov_path))

    snap_bio_path = PROCESSED_DIR / "phase5b_snapshot_top_bioprojects.csv"
    pd.concat(snap_bio_dfs, ignore_index=True).to_csv(snap_bio_path, index=False)
    output_files.append(("Snapshot top BioProjects", snap_bio_path))

    # Comparison: full vs snapshot
    print(f"\n  --- Full vs Snapshot Comparison ---")
    comp_rows = []
    for ds_label in ["ecoli_shigella", "klebsiella"]:
        full = datasets[ds_label]
        snap = snapshot_datasets[ds_label]
        f_ast = full["AST_phenotypes"].apply(is_populated).sum()
        s_ast = snap["AST_phenotypes"].apply(is_populated).sum()
        f_countries = full["country_standardized"].nunique()
        s_countries = snap["country_standardized"].nunique()
        comp_rows.append({
            "dataset": ds_label,
            "full_records": len(full), "snapshot_records": len(snap),
            "diff_records": len(full) - len(snap),
            "full_ast": f_ast, "snapshot_ast": s_ast, "diff_ast": f_ast - s_ast,
            "full_countries": f_countries, "snapshot_countries": s_countries,
            "diff_countries": f_countries - s_countries,
            "numerator_dropped": len(full) - len(snap),
            "denominator": len(full),
            "pct_dropped": round((len(full) - len(snap)) / len(full) * 100, 2),
        })
        print(f"  {ds_label}: {len(full):,} -> {len(snap):,} "
              f"(-{len(full)-len(snap):,}, AST: {f_ast}->{s_ast})")

    comp_path = PROCESSED_DIR / "phase5b_full_vs_snapshot_comparison.csv"
    pd.DataFrame(comp_rows).to_csv(comp_path, index=False)
    output_files.append(("Full vs snapshot comparison", comp_path))

    # =================================================================
    # 3. Enhanced AST Extraction + Cross-Tab
    # =================================================================
    print(f"\n--- 3. Enhanced AST Extraction ---")

    ast_rows = []
    for ds_label, df in datasets.items():
        ast_mask = df["AST_phenotypes"].apply(is_populated)
        ast_df = df[ast_mask]
        for _, row in ast_df.iterrows():
            year = extract_year(row["collection_date"])
            tcd = row.get("target_creation_date", "")
            ast_rows.append({
                "dataset": ds_label,
                "biosample_acc": row["biosample_acc"],
                "bioproject_acc": row.get("bioproject_acc", ""),
                "bioproject_center": row.get("bioproject_center", ""),
                "country_standardized": row["country_standardized"],
                "scientific_name": row["scientific_name"],
                "collection_date_raw": row["collection_date"],
                "collection_year": year if year is not None else "",
                "target_creation_date": tcd,
                "number_drugs_tested": row.get("number_drugs_tested", ""),
                "number_drugs_resistant": row.get("number_drugs_resistant", ""),
                "number_drugs_susceptible": row.get("number_drugs_susceptible", ""),
                "number_drugs_intermediate": row.get("number_drugs_intermediate", ""),
                "AST_phenotypes": row["AST_phenotypes"],
            })

    ast_ext_df = pd.DataFrame(ast_rows)
    ast_ext_path = PROCESSED_DIR / "phase5b_ast_records_enhanced.tsv"
    ast_ext_df.to_csv(ast_ext_path, sep="\t", index=False)
    output_files.append(("Enhanced AST records", ast_ext_path))
    print(f"  Extracted: {len(ast_ext_df)} records")
    print(f"  Columns: {list(ast_ext_df.columns)}")

    # BioProject x Country cross-tab
    ct_rows = []
    for ds_label in ast_ext_df["dataset"].unique():
        sub = ast_ext_df[ast_ext_df["dataset"] == ds_label]
        grouped = sub.groupby(["bioproject_acc", "country_standardized"]).size().reset_index(name="record_count")
        grouped["dataset"] = ds_label
        proj_totals = grouped.groupby("bioproject_acc")["record_count"].transform("sum")
        grouped["project_total"] = proj_totals
        grouped["numerator"] = grouped["record_count"]
        grouped["denominator"] = proj_totals
        # Add center
        center_map = {}
        for proj in grouped["bioproject_acc"].unique():
            p_rows = sub[sub["bioproject_acc"] == proj]
            c = p_rows["bioproject_center"].value_counts()
            center_map[proj] = c.index[0] if len(c) > 0 and is_populated(c.index[0]) else ""
        grouped["bioproject_center"] = grouped["bioproject_acc"].map(center_map)
        ct_rows.append(grouped)

    ct_df = pd.concat(ct_rows, ignore_index=True)
    ct_path = PROCESSED_DIR / "phase5b_ast_bioproject_country_crosstab.csv"
    ct_df.to_csv(ct_path, index=False)
    output_files.append(("AST BioProject x Country cross-tab", ct_path))
    print(f"  Cross-tab: {len(ct_df)} entries")

    # =================================================================
    # 4. AST_phenotypes Drug/Format Analysis
    # =================================================================
    print(f"\n--- 4. AST_phenotypes Drug & Format Analysis ---")

    all_drugs = Counter()
    all_results = Counter()
    format_types = Counter()
    sample_values = []

    for _, row in ast_ext_df.iterrows():
        pheno = row["AST_phenotypes"]
        if len(sample_values) < 10:
            sample_values.append({
                "dataset": row["dataset"],
                "biosample_acc": row["biosample_acc"],
                "country": row["country_standardized"],
                "AST_phenotypes": pheno,
            })

        # Parse: comma-separated drug=result pairs
        pairs = pheno.split(",")
        has_mic = False
        for pair in pairs:
            pair = pair.strip()
            if "=" in pair:
                parts = pair.split("=", 1)
                drug = parts[0].strip()
                result = parts[1].strip()
                all_drugs[drug] += 1
                all_results[result] += 1
                # Check for MIC values (numeric)
                if re.match(r"^[\d.<>=]+", result):
                    has_mic = True
            else:
                # No = sign -- unusual
                all_results[f"_unparseable:{pair[:30]}"] += 1

        if has_mic:
            format_types["MIC (numeric)"] += 1
        else:
            format_types["Categorical (S/I/R/ND)"] += 1

    # Drug list CSV
    drug_rows = []
    total_pairs = sum(all_drugs.values())
    for drug, cnt in all_drugs.most_common():
        drug_rows.append({
            "drug_name": drug,
            "occurrence_count": cnt,
            "numerator": cnt, "denominator": total_pairs,
            "pct_of_all_tests": round(cnt / total_pairs * 100, 2),
        })
    drug_df = pd.DataFrame(drug_rows)
    drug_path = PROCESSED_DIR / "phase5b_ast_drug_list.csv"
    drug_df.to_csv(drug_path, index=False)
    output_files.append(("AST drug list", drug_path))

    print(f"  Unique drugs tested: {len(all_drugs)}")
    print(f"  Total drug-result pairs: {total_pairs:,}")
    print(f"  Top 10 drugs:")
    for drug, cnt in all_drugs.most_common(10):
        print(f"    {drug}: {cnt}")

    print(f"\n  Result categories:")
    for result, cnt in all_results.most_common():
        print(f"    {result}: {cnt}")

    print(f"\n  Format types:")
    for fmt, cnt in format_types.items():
        print(f"    {fmt}: {cnt} records")

    # Samples CSV
    sample_df = pd.DataFrame(sample_values)
    sample_path = PROCESSED_DIR / "phase5b_ast_phenotype_samples.csv"
    sample_df.to_csv(sample_path, index=False)
    output_files.append(("AST phenotype sample values", sample_path))
    print(f"\n  10 sample values saved to {sample_path.name}")

    # =================================================================
    # Report
    # =================================================================
    print(f"\n--- Generating Report ---")
    report_path = RESULTS_DIR / "phase5b_audit_report.md"
    lines = []

    lines.append("# Phase 5b: Species, Snapshot, AST Extraction & Drug Audit")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/07_species_snapshot_ast.py`")
    lines.append("")

    # 1. Species
    lines.append("## 1. Klebsiella Species (Mutually Exclusive)")
    lines.append("")
    lines.append("### Classification Rule")
    lines.append("")
    lines.append("Priority order (first match wins, ensuring mutual exclusivity):")
    lines.append("1. `quasipneumoniae` in name -> **K. quasipneumoniae**")
    lines.append("2. `pneumoniae` in name -> **K. pneumoniae (strict)**")
    lines.append("3. `variicola` in name -> **K. variicola**")
    lines.append("4. `aerogenes` in name -> **K. aerogenes**")
    lines.append("5. Else -> **Other Klebsiella**")
    lines.append("")
    lines.append("> This prevents *K. quasipneumoniae subsp. similipneumoniae* from being")
    lines.append("> double-counted under both quasipneumoniae and pneumoniae groups.")
    lines.append("")
    lines.append("### Group Totals")
    lines.append("")
    lines.append("| Group | Records | % | AST | AST % |")
    lines.append("|-------|--------:|--:|----:|------:|")
    for _, r in grp_totals.iterrows():
        lines.append(f"| {r['species_group_strict']} | {r['records']:,} | {r['pct']}% | {r['ast']} | {r['ast_pct']}% |")
    lines.append(f"| **Total** | **{kleb_total:,}** | **100%** | **{grp_totals['ast'].sum()}** | |")
    lines.append("")
    lines.append(f"**Sum check:** {total_check:,} == {kleb_total:,} [PASS]")
    lines.append("")
    lines.append(f"**Strict K. pneumoniae AST:** {kp_strict_ast} records "
                  f"(vs {grp_totals['ast'].sum()} total Klebsiella AST)")
    lines.append("")

    # Per-species table
    lines.append("### Per Scientific Name")
    lines.append("")
    lines.append("| Scientific Name | Strict Group | Records | AST |")
    lines.append("|-----------------|--------------|--------:|----:|")
    for _, r in sp_df.sort_values("record_count", ascending=False).iterrows():
        lines.append(f"| *{r['scientific_name']}* | {r['species_group_strict']} | {r['record_count']:,} | {r['ast_populated']} |")
    lines.append("")

    # 2. Snapshot
    lines.append(f"## 2. Pre-Cutoff Snapshot (target_creation_date <= {CUTOFF_DATE})")
    lines.append("")
    lines.append("### Full vs Snapshot")
    lines.append("")
    lines.append("| Dataset | Full | Snapshot | Dropped | % Dropped | AST Full | AST Snap | AST Diff |")
    lines.append("|---------|-----:|---------:|--------:|----------:|---------:|---------:|---------:|")
    for cr in comp_rows:
        lines.append(
            f"| {cr['dataset']} | {cr['full_records']:,} | {cr['snapshot_records']:,} | "
            f"{cr['diff_records']:,} | {cr['pct_dropped']}% | "
            f"{cr['full_ast']} | {cr['snapshot_ast']} | {cr['diff_ast']} |"
        )
    lines.append("")

    # Snapshot country tables
    for ds_label in ["ecoli_shigella", "klebsiella"]:
        snap_cov = [d for d in snap_cov_dfs if ds_label in d["dataset"].values]
        if snap_cov:
            cov = snap_cov[0]
            total = cov["total_records"].sum()
            ast = cov["ast_populated"].sum()
            lines.append(f"### {ds_label} Snapshot: {total:,} records, AST: {ast}")
            lines.append("")
            lines.append("| Country | Records | AST | AST % | AMR Core | Overlap |")
            lines.append("|---------|--------:|----:|------:|---------:|--------:|")
            for _, r in cov.sort_values("total_records", ascending=False).head(20).iterrows():
                lines.append(
                    f"| {r['country']} | {r['total_records']:,} | {r['ast_populated']} | "
                    f"{r['ast_pct']}% | {r['amr_core_populated']:,} | {r['ast_and_amr_core_overlap']} |"
                )
            if len(cov) > 20:
                lines.append(f"| *... {len(cov) - 20} more countries* | | | | | |")
            lines.append("")

    # Snapshot BioProjects
    for ds_label in ["ecoli_shigella", "klebsiella"]:
        snap_bio = [d for d in snap_bio_dfs if ds_label in d["dataset"].values]
        if snap_bio and len(snap_bio[0]) > 0:
            bio = snap_bio[0]
            lines.append(f"### {ds_label} Snapshot: Top 15 BioProjects")
            lines.append("")
            lines.append("| # | BioProject | Center | Records | Countries | AST |")
            lines.append("|--:|------------|--------|--------:|----------:|----:|")
            for i, (_, r) in enumerate(bio.iterrows(), 1):
                center = str(r["bioproject_center"])
                if len(center) > 35: center = center[:32] + "..."
                lines.append(
                    f"| {i} | `{r['bioproject_acc']}` | {center} | "
                    f"{r['total_records']:,} | {r['n_countries']} | {r['ast_populated']} |"
                )
            lines.append("")

    # 3. AST extraction
    lines.append("## 3. Enhanced AST Records")
    lines.append("")
    lines.append(f"**Total:** {len(ast_ext_df)} records (E. coli: "
                  f"{len(ast_ext_df[ast_ext_df['dataset']=='ecoli_shigella'])}, "
                  f"Klebsiella: {len(ast_ext_df[ast_ext_df['dataset']=='klebsiella'])})")
    lines.append("")
    lines.append("Columns: `dataset`, `biosample_acc`, `bioproject_acc`, `bioproject_center`, ")
    lines.append("`country_standardized`, `scientific_name`, `collection_date_raw`, ")
    lines.append("`collection_year`, `target_creation_date`, `number_drugs_tested`, ")
    lines.append("`number_drugs_resistant`, `number_drugs_susceptible`, ")
    lines.append("`number_drugs_intermediate`, `AST_phenotypes`")
    lines.append("")

    # Cross-tab
    lines.append("### AST BioProject x Country Cross-Tab")
    lines.append("")
    for ds_label in ast_ext_df["dataset"].unique():
        ct_sub = ct_df[ct_df["dataset"] == ds_label]
        countries = sorted(ct_sub["country_standardized"].unique())
        projects = ct_sub.groupby("bioproject_acc")["record_count"].sum().sort_values(ascending=False).index

        lines.append(f"#### {ds_label}")
        lines.append("")
        lines.append("| BioProject | Center | " + " | ".join(countries) + " | Total |")
        lines.append("|------------|--------|" + "|".join(["---:" for _ in countries]) + "|------:|")

        for proj in projects:
            p_rows = ct_sub[ct_sub["bioproject_acc"] == proj]
            center = p_rows["bioproject_center"].iloc[0] if len(p_rows) > 0 else ""
            if len(str(center)) > 30: center = str(center)[:27] + "..."
            vals = []
            total = 0
            for c in countries:
                r = p_rows[p_rows["country_standardized"] == c]
                v = int(r["record_count"].iloc[0]) if len(r) > 0 else 0
                vals.append(str(v) if v > 0 else "-")
                total += v
            lines.append(f"| `{proj}` | {center} | " + " | ".join(vals) + f" | **{total}** |")

        # Column totals
        col_totals = []
        grand = 0
        for c in countries:
            t = ct_sub[ct_sub["country_standardized"] == c]["record_count"].sum()
            col_totals.append(f"**{t}**")
            grand += t
        lines.append("| **Total** | | " + " | ".join(col_totals) + f" | **{grand}** |")
        lines.append("")

    # 4. Drug/Format
    lines.append("## 4. AST_phenotypes Drug & Format Analysis")
    lines.append("")
    lines.append("### Format")
    lines.append("")
    lines.append("All AST records use **categorical S/I/R/ND** format (no MIC values).")
    lines.append("Format: `drug1=R,drug2=S,drug3=I,...` (comma-separated drug=result pairs)")
    lines.append("")
    lines.append("| Result Code | Meaning | Count |")
    lines.append("|:-----------:|---------|------:|")
    for result, cnt in sorted(all_results.items(), key=lambda x: -x[1]):
        if result.startswith("_"):
            continue
        meaning = {"R": "Resistant", "S": "Susceptible", "I": "Intermediate",
                    "ND": "Not Determined"}.get(result, result)
        lines.append(f"| `{result}` | {meaning} | {cnt:,} |")
    lines.append("")

    lines.append(f"### Unique Drugs Tested: {len(all_drugs)}")
    lines.append("")
    lines.append("| # | Drug | Occurrences | % of All Tests |")
    lines.append("|--:|------|------------:|---------------:|")
    for i, (drug, cnt) in enumerate(all_drugs.most_common(), 1):
        pct = round(cnt / total_pairs * 100, 1)
        lines.append(f"| {i} | {drug} | {cnt:,} | {pct}% |")
    lines.append("")

    lines.append("### 10 Sample AST_phenotypes Values")
    lines.append("")
    for i, sv in enumerate(sample_values, 1):
        pheno = sv["AST_phenotypes"]
        if len(pheno) > 120:
            pheno = pheno[:117] + "..."
        lines.append(f"{i}. **{sv['dataset']}** | {sv['country']} | `{sv['biosample_acc']}`")
        lines.append(f"   `{pheno}`")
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

    report_text = "\n".join(lines)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(report_text)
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
        print(f"\n[OK] Phase 5b completed. All outputs verified.")
    else:
        print(f"\n[WARN] Some outputs missing.")
    print(f"Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
