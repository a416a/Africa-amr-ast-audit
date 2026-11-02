#!/usr/bin/env python3
"""
08_main_and_supplementary_tables.py
=====================================
Africa AMR -- Main analysis tables on full data (9 Oct 2026 snapshot)
and supplementary tables on pre-cutoff data (<=24 Aug 2026).

Main outputs -> data/processed/main_tables/
Supplementary outputs -> data/processed/supplementary_24aug/

Does NOT modify raw files or any previous outputs.
All CSVs include numerator/denominator columns.

Usage:
    python scripts/08_main_and_supplementary_tables.py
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
MAIN_DIR = PROCESSED_DIR / "main_tables"
SUPP_DIR = PROCESSED_DIR / "supplementary_24aug"
RESULTS_DIR = PROJECT_ROOT / "results" / "phase6"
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
    if pd.isna(v): return True
    return str(v).strip().lower() in NULL_SENTINELS

def is_populated(v) -> bool:
    return not is_null(v)

def parse_target_date(s: str):
    if is_null(s): return None
    s = str(s).strip()
    for fmt in ("%Y-%m-%d", "%Y-%m-%dT%H:%M:%SZ", "%Y-%m-%dT%H:%M:%S"):
        try: return datetime.strptime(s, fmt).date()
        except ValueError: continue
    return None

def extract_year(date_str: str):
    if is_null(date_str): return None
    s = str(date_str).strip()
    if "/" in s:
        parts = s.split("/")
        if len(parts) == 2:
            m0 = re.match(r"(\d{4})", parts[0].strip())
            if m0 and int(m0.group(1)) == 1900: return None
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

def classify_klebsiella(name: str) -> str:
    s = str(name).lower()
    if "quasipneumoniae" in s: return "K. quasipneumoniae"
    elif "pneumoniae" in s: return "K. pneumoniae (strict)"
    elif "variicola" in s: return "K. variicola"
    elif "aerogenes" in s: return "K. aerogenes"
    else: return "Other Klebsiella"

def classify_ecoli(name: str) -> tuple:
    s = str(name).lower()
    if is_null(name): return ("unknown", "unknown")
    if "shigella" in s:
        if "sonnei" in s: return ("Shigella", "Shigella sonnei")
        elif "flexneri" in s: return ("Shigella", "Shigella flexneri")
        elif "boydii" in s: return ("Shigella", "Shigella boydii")
        elif "dysenteriae" in s: return ("Shigella", "Shigella dysenteriae")
        else: return ("Shigella", "Shigella sp.")
    elif "escherichia" in s: return ("Escherichia coli", "Escherichia coli")
    else: return ("Other", str(name).strip())

def load_chunked(path: Path) -> pd.DataFrame:
    chunks = []
    for chunk in pd.read_csv(path, sep="\t", dtype=str,
                              keep_default_na=False, chunksize=50000):
        chunks.append(chunk)
    return pd.concat(chunks, ignore_index=True)


# =========================================================================
# Table generators
# =========================================================================
def make_country_coverage(df, dataset, label):
    """Table 1: Country-wise total, AST, AMR core, overlap."""
    rows = []
    for country in sorted(df["country_standardized"].unique()):
        sub = df[df["country_standardized"] == country]
        n = len(sub)
        ast = sub["AST_phenotypes"].apply(is_populated).sum()
        amr = sub["AMR_genotypes_core"].apply(is_populated).sum()
        both = (sub["AST_phenotypes"].apply(is_populated) &
                sub["AMR_genotypes_core"].apply(is_populated)).sum()
        rows.append({
            "dataset": dataset, "table_version": label,
            "country": country, "total_records": n,
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
            "ast_pct": round(ast/n*100, 2) if n else 0,
            "amr_core_populated": amr, "amr_core_numerator": amr, "amr_core_denominator": n,
            "amr_core_pct": round(amr/n*100, 2) if n else 0,
            "ast_and_amr_core_overlap": both,
            "overlap_numerator": both, "overlap_denominator": n,
            "overlap_pct": round(both/n*100, 2) if n else 0,
        })
    return pd.DataFrame(rows)


def make_top_bioprojects(df, dataset, label, top_n=15):
    """Table 2: Top N BioProjects."""
    valid = df[df["bioproject_acc"].apply(is_populated)]
    if len(valid) == 0: return pd.DataFrame()
    proj_counts = valid["bioproject_acc"].value_counts()
    top = proj_counts.head(top_n).index.tolist()
    rows = []
    for proj in top:
        p = valid[valid["bioproject_acc"] == proj]
        n = len(p)
        center = ""
        if "bioproject_center" in p.columns:
            c = p["bioproject_center"].value_counts()
            if len(c) > 0 and is_populated(c.index[0]): center = c.index[0]
        countries = p["country_standardized"].value_counts()
        c_str = "; ".join([f"{c}: {cnt}" for c, cnt in countries.items()])
        ast = p["AST_phenotypes"].apply(is_populated).sum()
        rows.append({
            "dataset": dataset, "table_version": label,
            "bioproject_acc": proj, "bioproject_center": center,
            "total_records": n,
            "numerator_total": n, "denominator_total": len(valid),
            "pct_of_dataset": round(n/len(valid)*100, 2),
            "n_countries": len(countries), "country_breakdown": c_str,
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
            "ast_pct": round(ast/n*100, 2) if n else 0,
        })
    return pd.DataFrame(rows)


def make_klebsiella_species(df, label):
    """Table 3: Mutually exclusive Klebsiella species."""
    total = len(df)
    rows = []
    for sn, cnt in df["scientific_name"].value_counts().items():
        grp = classify_klebsiella(sn)
        mask = df["scientific_name"] == sn
        ast = df[mask]["AST_phenotypes"].apply(is_populated).sum()
        rows.append({
            "table_version": label, "scientific_name": sn,
            "species_group_strict": grp,
            "record_count": cnt, "numerator": cnt, "denominator": total,
            "pct": round(cnt/total*100, 2),
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": cnt,
            "ast_pct": round(ast/cnt*100, 2) if cnt else 0,
        })
    return pd.DataFrame(rows)


def make_klebsiella_groups(species_df, total, label):
    """Table 3b: species group totals."""
    grp = species_df.groupby("species_group_strict").agg(
        records=("record_count", "sum"), ast=("ast_populated", "sum")
    ).sort_values("records", ascending=False).reset_index()
    grp["table_version"] = label
    grp["numerator"] = grp["records"]
    grp["denominator"] = total
    grp["pct"] = (grp["records"]/total*100).round(2)
    grp["ast_numerator"] = grp["ast"]
    grp["ast_denominator"] = grp["records"]
    grp["ast_pct"] = (grp["ast"]/grp["records"]*100).round(2)
    return grp


def make_ecoli_shigella_split(df, label):
    """Table 4: E. coli vs Shigella."""
    total = len(df)
    classifications = df["scientific_name"].apply(classify_ecoli)
    genus = [c[0] for c in classifications]
    species = [c[1] for c in classifications]
    rows = []
    # Genus level
    genus_counts = Counter(genus)
    for g, cnt in genus_counts.most_common():
        mask = [ge == g for ge in genus]
        ast = df.loc[mask, "AST_phenotypes"].apply(is_populated).sum()
        rows.append({
            "table_version": label, "level": "genus",
            "name": g, "record_count": cnt,
            "numerator": cnt, "denominator": total,
            "pct": round(cnt/total*100, 2),
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": cnt,
            "ast_pct": round(ast/cnt*100, 2) if cnt else 0,
        })
    # Species level
    sp_counts = Counter(species)
    for sp, cnt in sp_counts.most_common():
        mask = [s == sp for s in species]
        ast = df.loc[mask, "AST_phenotypes"].apply(is_populated).sum()
        rows.append({
            "table_version": label, "level": "species",
            "name": sp, "record_count": cnt,
            "numerator": cnt, "denominator": total,
            "pct": round(cnt/total*100, 2),
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": cnt,
            "ast_pct": round(ast/cnt*100, 2) if cnt else 0,
        })
    return pd.DataFrame(rows)


def make_ast_year_dist(df, dataset, label):
    """Table 5: AST-populated records year distribution."""
    ast_mask = df["AST_phenotypes"].apply(is_populated)
    ast_df = df[ast_mask].copy()
    if len(ast_df) == 0:
        return pd.DataFrame(columns=["dataset","table_version","collection_year",
                                      "record_count","numerator","denominator","pct"])
    ast_df["_year"] = ast_df["collection_date"].apply(extract_year)
    total = len(ast_df)
    rows = []
    for yr, cnt in ast_df["_year"].value_counts().sort_index().items():
        rows.append({
            "dataset": dataset, "table_version": label,
            "collection_year": yr if pd.notna(yr) else "missing",
            "record_count": cnt,
            "numerator": cnt, "denominator": total,
            "pct": round(cnt/total*100, 2),
        })
    return pd.DataFrame(rows)


def make_summary_row(df, dataset, label):
    """Summary statistics row."""
    n = len(df)
    ast = df["AST_phenotypes"].apply(is_populated).sum()
    amr = df["AMR_genotypes_core"].apply(is_populated).sum()
    both = (df["AST_phenotypes"].apply(is_populated) &
            df["AMR_genotypes_core"].apply(is_populated)).sum()
    countries = df["country_standardized"].nunique()
    zero_ast = countries - len(df[df["AST_phenotypes"].apply(is_populated)]["country_standardized"].unique())
    return {
        "dataset": dataset, "table_version": label,
        "total_records": n, "unique_biosample": df["biosample_acc"].nunique(),
        "countries": countries, "countries_with_ast": countries - zero_ast,
        "countries_zero_ast": zero_ast,
        "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
        "ast_pct": round(ast/n*100, 2) if n else 0,
        "amr_core_populated": amr, "amr_core_numerator": amr, "amr_core_denominator": n,
        "amr_core_pct": round(amr/n*100, 2) if n else 0,
        "overlap": both, "overlap_numerator": both, "overlap_denominator": n,
    }


# =========================================================================
def write_report(main_data, supp_data, output_files, report_path):
    """Generate the combined report."""
    lines = []
    lines.append("# Phase 6: Main Tables (9 Oct) and Supplementary (24 Aug Cutoff)")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/08_main_and_supplementary_tables.py`")
    lines.append("")
    lines.append("> **Main tables** use all available records (NCBI snapshot up to 9 October 2026).")
    lines.append(f"> **Supplementary tables** use only records with `target_creation_date <= {CUTOFF_DATE}`.")
    lines.append("> Raw files are not modified.")
    lines.append("")

    # Summary comparison
    lines.append("## Summary Comparison")
    lines.append("")
    lines.append("| Metric | E. coli Main | E. coli Supp | Kleb Main | Kleb Supp |")
    lines.append("|--------|:------------:|:------------:|:---------:|:---------:|")
    for metric in ["total_records", "countries", "countries_with_ast", "ast_populated", "amr_core_populated", "overlap"]:
        ec_m = main_data["summary"]["ecoli_shigella"].get(metric, "")
        ec_s = supp_data["summary"]["ecoli_shigella"].get(metric, "")
        kl_m = main_data["summary"]["klebsiella"].get(metric, "")
        kl_s = supp_data["summary"]["klebsiella"].get(metric, "")
        label = metric.replace("_", " ")
        # Format
        for v in [ec_m, ec_s, kl_m, kl_s]:
            pass
        lines.append(f"| {label} | {ec_m:,} | {ec_s:,} | {kl_m:,} | {kl_s:,} |")
    lines.append("")

    # Main tables detail
    for version_label, data, dir_label in [("Main (9 Oct)", main_data, "main_tables"),
                                             ("Supplementary (<=24 Aug)", supp_data, "supplementary_24aug")]:
        lines.append(f"## {version_label}")
        lines.append("")

        # Table 1: Country coverage (top 20 per dataset)
        for ds in ["ecoli_shigella", "klebsiella"]:
            cov = data["country_coverage"][ds]
            total = cov["total_records"].sum()
            ast_total = cov["ast_populated"].sum()
            lines.append(f"### {ds} -- Country Coverage ({total:,} records, AST: {ast_total})")
            lines.append("")
            lines.append("| Country | Records | AST | AST % | AMR Core | Overlap |")
            lines.append("|---------|--------:|----:|------:|---------:|--------:|")
            for _, r in cov.sort_values("total_records", ascending=False).head(20).iterrows():
                lines.append(
                    f"| {r['country']} | {r['total_records']:,} | "
                    f"{r['ast_populated']} | {r['ast_pct']}% | "
                    f"{r['amr_core_populated']:,} | {r['ast_and_amr_core_overlap']} |"
                )
            if len(cov) > 20:
                remaining = len(cov) - 20
                rem_records = cov.sort_values("total_records", ascending=False).iloc[20:]["total_records"].sum()
                lines.append(f"| *... {remaining} more* | *{rem_records:,}* | | | | |")
            lines.append("")

        # Table 2: Top BioProjects
        for ds in ["ecoli_shigella", "klebsiella"]:
            bio = data["bioprojects"][ds]
            if len(bio) == 0: continue
            lines.append(f"### {ds} -- Top 15 BioProjects")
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

        # Table 3: Klebsiella species
        if "kleb_groups" in data:
            kg = data["kleb_groups"]
            lines.append(f"### Klebsiella Species Groups (Mutually Exclusive)")
            lines.append("")
            lines.append("| Group | Records | % | AST |")
            lines.append("|-------|--------:|--:|----:|")
            for _, r in kg.iterrows():
                lines.append(f"| {r['species_group_strict']} | {r['records']:,} | {r['pct']}% | {r['ast']} |")
            lines.append(f"| **Total** | **{kg['records'].sum():,}** | | **{kg['ast'].sum()}** |")
            lines.append("")

        # Table 4: E. coli vs Shigella
        if "ecoli_split" in data:
            es = data["ecoli_split"]
            genus = es[es["level"] == "genus"]
            lines.append(f"### E. coli vs Shigella")
            lines.append("")
            lines.append("| Genus | Records | % | AST |")
            lines.append("|-------|--------:|--:|----:|")
            for _, r in genus.sort_values("record_count", ascending=False).iterrows():
                lines.append(f"| {r['name']} | {r['record_count']:,} | {r['pct']}% | {r['ast_populated']} |")
            lines.append("")
            species = es[es["level"] == "species"].sort_values("record_count", ascending=False)
            if len(species) > 1:
                lines.append("| Species | Records | % |")
                lines.append("|---------|--------:|--:|")
                for _, r in species.iterrows():
                    lines.append(f"| *{r['name']}* | {r['record_count']:,} | {r['pct']}% |")
                lines.append("")

        # Table 5: AST year dist
        for ds in ["ecoli_shigella", "klebsiella"]:
            yr = data["ast_year"][ds]
            if len(yr) == 0: continue
            total_ast = yr["record_count"].sum()
            lines.append(f"### {ds} -- AST Year Distribution ({total_ast} records)")
            lines.append("")
            lines.append("| Year | Records | % |")
            lines.append("|-----:|--------:|--:|")
            for _, r in yr.sort_values("collection_year").iterrows():
                lines.append(f"| {r['collection_year']} | {r['record_count']} | {r['pct']}% |")
            lines.append("")

    # Output files
    lines.append("## Output Files")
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
    return report_path


# =========================================================================
def run_all_tables(datasets, label, out_dir):
    """Run all table generators on a set of datasets. Returns dict of results."""
    out_dir.mkdir(parents=True, exist_ok=True)
    results = {
        "country_coverage": {}, "bioprojects": {},
        "ast_year": {}, "summary": {},
    }
    output_files = []

    # Table 1: Country coverage
    cov_dfs = []
    for ds, df in datasets.items():
        cov = make_country_coverage(df, ds, label)
        results["country_coverage"][ds] = cov
        cov_dfs.append(cov)
    cov_path = out_dir / "country_coverage.csv"
    pd.concat(cov_dfs, ignore_index=True).to_csv(cov_path, index=False)
    output_files.append(("Country coverage", cov_path))

    # Table 2: Top BioProjects
    bio_dfs = []
    for ds, df in datasets.items():
        bio = make_top_bioprojects(df, ds, label)
        results["bioprojects"][ds] = bio
        bio_dfs.append(bio)
    bio_path = out_dir / "top_bioprojects.csv"
    pd.concat(bio_dfs, ignore_index=True).to_csv(bio_path, index=False)
    output_files.append(("Top 15 BioProjects", bio_path))

    # Table 3: Klebsiella species
    kleb_df = datasets.get("klebsiella")
    if kleb_df is not None and len(kleb_df) > 0:
        sp = make_klebsiella_species(kleb_df, label)
        sp_path = out_dir / "klebsiella_species.csv"
        sp.to_csv(sp_path, index=False)
        output_files.append(("Klebsiella species", sp_path))

        grp = make_klebsiella_groups(sp, len(kleb_df), label)
        grp_path = out_dir / "klebsiella_groups.csv"
        grp.to_csv(grp_path, index=False)
        output_files.append(("Klebsiella groups", grp_path))
        results["kleb_groups"] = grp

        # Sum check
        total_check = grp["records"].sum()
        assert total_check == len(kleb_df), f"Sum {total_check} != {len(kleb_df)}"

    # Table 4: E. coli vs Shigella
    ec_df = datasets.get("ecoli_shigella")
    if ec_df is not None and len(ec_df) > 0:
        es = make_ecoli_shigella_split(ec_df, label)
        es_path = out_dir / "ecoli_shigella_split.csv"
        es.to_csv(es_path, index=False)
        output_files.append(("E. coli / Shigella split", es_path))
        results["ecoli_split"] = es

    # Table 5: AST year distribution
    yr_dfs = []
    for ds, df in datasets.items():
        yr = make_ast_year_dist(df, ds, label)
        results["ast_year"][ds] = yr
        yr_dfs.append(yr)
    yr_path = out_dir / "ast_year_distribution.csv"
    pd.concat(yr_dfs, ignore_index=True).to_csv(yr_path, index=False)
    output_files.append(("AST year distribution", yr_path))

    # Summary
    summary_rows = []
    for ds, df in datasets.items():
        s = make_summary_row(df, ds, label)
        results["summary"][ds] = s
        summary_rows.append(s)
    sum_path = out_dir / "summary.csv"
    pd.DataFrame(summary_rows).to_csv(sum_path, index=False)
    output_files.append(("Summary statistics", sum_path))

    return results, output_files


# =========================================================================
def main():
    print("=" * 70)
    print("Phase 6: Main Tables (9 Oct) and Supplementary (24 Aug Cutoff)")
    print(f"Started: {PROCESSING_DATE}")
    print("=" * 70)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Load full datasets
    full_datasets = {}
    for label, path in AFRICA_FILES.items():
        if not path.exists():
            print(f"ERROR: {path} not found"); sys.exit(1)
        df = load_chunked(path)
        full_datasets[label] = df
        print(f"  Loaded {label}: {len(df):,} records")

    # Create snapshot datasets (<=24 Aug)
    snap_datasets = {}
    for ds_label, df in full_datasets.items():
        df["_tcd"] = df["target_creation_date"].apply(parse_target_date)
        mask = df["_tcd"].apply(lambda d: d is not None and d <= CUTOFF_DATE)
        snap = df[mask].copy()
        snap_datasets[ds_label] = snap
        print(f"  {ds_label} snapshot: {len(df):,} -> {len(snap):,} "
              f"(dropped {len(df)-len(snap):,})")

    # ===================================================================
    # Main tables (full data = 9 Oct snapshot)
    # ===================================================================
    print(f"\n{'='*70}")
    print("MAIN TABLES (all records, 9 Oct 2026 snapshot)")
    print(f"{'='*70}")
    main_results, main_files = run_all_tables(full_datasets, "main_9oct", MAIN_DIR)

    for ds in ["ecoli_shigella", "klebsiella"]:
        s = main_results["summary"][ds]
        print(f"  {ds}: {s['total_records']:,} records, {s['countries']} countries, "
              f"AST={s['ast_populated']}, AMR Core={s['amr_core_populated']:,}")

    # ===================================================================
    # Supplementary tables (<=24 Aug cutoff)
    # ===================================================================
    print(f"\n{'='*70}")
    print(f"SUPPLEMENTARY TABLES (target_creation_date <= {CUTOFF_DATE})")
    print(f"{'='*70}")
    supp_results, supp_files = run_all_tables(snap_datasets, "supp_24aug", SUPP_DIR)

    for ds in ["ecoli_shigella", "klebsiella"]:
        s = supp_results["summary"][ds]
        print(f"  {ds}: {s['total_records']:,} records, {s['countries']} countries, "
              f"AST={s['ast_populated']}, AMR Core={s['amr_core_populated']:,}")

    # ===================================================================
    # Comparison table
    # ===================================================================
    print(f"\n--- Comparison: Main vs Supplementary ---")
    comp_rows = []
    for ds in ["ecoli_shigella", "klebsiella"]:
        m = main_results["summary"][ds]
        s = supp_results["summary"][ds]
        comp_rows.append({
            "dataset": ds,
            "main_records": m["total_records"], "supp_records": s["total_records"],
            "diff_records": m["total_records"] - s["total_records"],
            "main_countries": m["countries"], "supp_countries": s["countries"],
            "diff_countries": m["countries"] - s["countries"],
            "main_ast": m["ast_populated"], "supp_ast": s["ast_populated"],
            "diff_ast": m["ast_populated"] - s["ast_populated"],
            "main_amr_core": m["amr_core_populated"], "supp_amr_core": s["amr_core_populated"],
            "diff_amr_core": m["amr_core_populated"] - s["amr_core_populated"],
            "numerator_dropped": m["total_records"] - s["total_records"],
            "denominator": m["total_records"],
            "pct_dropped": round((m["total_records"]-s["total_records"])/m["total_records"]*100, 2),
        })
        print(f"  {ds}: {m['total_records']:,} -> {s['total_records']:,} "
              f"(-{m['total_records']-s['total_records']:,}), "
              f"AST: {m['ast_populated']}->{s['ast_populated']}")

    comp_path = PROCESSED_DIR / "phase6_main_vs_supplementary.csv"
    pd.DataFrame(comp_rows).to_csv(comp_path, index=False)
    all_output_files = main_files + supp_files + [("Main vs Supp comparison", comp_path)]

    # ===================================================================
    # Report
    # ===================================================================
    print(f"\n--- Generating Report ---")
    report_path = RESULTS_DIR / "phase6_tables_report.md"
    write_report(main_results, supp_results, all_output_files, report_path)
    all_output_files.append(("Report", report_path))
    print(f"  Saved: {report_path}")

    # ===================================================================
    # Verification
    # ===================================================================
    print(f"\n{'='*70}")
    print("Output Verification")
    print(f"{'='*70}")
    all_ok = True
    for desc, path in all_output_files:
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        if not exists: all_ok = False
        print(f"  {status} {path.relative_to(PROJECT_ROOT)} ({size:.1f} KB)")

    if all_ok:
        print(f"\n[OK] Phase 6 completed. All outputs verified.")
    else:
        print(f"\n[WARN] Some outputs missing.")
    print(f"Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
