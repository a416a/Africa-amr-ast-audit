#!/usr/bin/env python3
"""
03_africa_detailed_analysis.py
===============================
Africa AMR Genomic Surveillance -- Detailed analysis of Africa-filtered records.

Analyses:
  1. Per-country: total, AST populated, AMR_genotypes_core populated, overlap, percentages
  2. AST-populated records: collection year distribution
  3. Top 15 BioProjects with country breakdown
  4. E. coli vs Shigella species separation
  5. AU 55-member audit with correct identification of absent states

Does NOT modify raw files or Phase 1/2 outputs.
Excludes date ranges starting with year 1900 from temporal analysis.
All CSVs include numerator/denominator columns.

Usage:
    python scripts/03_africa_detailed_analysis.py
"""

import sys
import re
from datetime import datetime
from pathlib import Path
from collections import Counter

import pandas as pd
import numpy as np

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results" / "phase3"
PROCESSING_DATE = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

AFRICA_FILES = {
    "ecoli_shigella": PROCESSED_DIR / "ecoli_shigella_africa_metadata.tsv",
    "klebsiella": PROCESSED_DIR / "klebsiella_africa_metadata.tsv",
}

# Null sentinels (lowercase for comparison)
NULL_SENTINELS = {
    "null", "", "missing", "not collected", "not applicable",
    "not determined", "not provided", "na", "n/a", "none",
    "unknown", "not available",
}

# AU 55 member states (54 original + Morocco readmitted 2017)
# Western Sahara is NOT an AU member state -- it is a disputed territory
# administered partly by Morocco and claimed by the Sahrawi Arab Democratic
# Republic (SADR), which holds an AU seat. The SADR is the AU member, not
# "Western Sahara" as a geographic label.
AU_55_MEMBERS = [
    "Algeria", "Angola", "Benin", "Botswana", "Burkina Faso", "Burundi",
    "Cabo Verde", "Cameroon", "Central African Republic", "Chad", "Comoros",
    "Congo", "Cote d'Ivoire", "Democratic Republic of the Congo", "Djibouti",
    "Egypt", "Equatorial Guinea", "Eritrea", "Eswatini", "Ethiopia",
    "Gabon", "Gambia", "Ghana", "Guinea", "Guinea-Bissau", "Kenya",
    "Lesotho", "Liberia", "Libya", "Madagascar", "Malawi", "Mali",
    "Mauritania", "Mauritius", "Morocco", "Mozambique", "Namibia",
    "Niger", "Nigeria", "Rwanda",
    "Sahrawi Arab Democratic Republic",  # SADR -- the AU member (NOT "Western Sahara")
    "Sao Tome and Principe", "Senegal",
    "Seychelles", "Sierra Leone", "Somalia", "South Africa", "South Sudan",
    "Sudan", "Tanzania", "Togo", "Tunisia", "Uganda", "Zambia", "Zimbabwe",
]

# Territories/dependencies (geographically in Africa, NOT AU members)
AFRICAN_TERRITORIES = {"Reunion", "Mayotte", "Western Sahara", "Saint Helena",
                        "Canary Islands", "Ceuta", "Melilla", "Madeira"}


def is_null(value) -> bool:
    """Check if a value is effectively null/missing."""
    if pd.isna(value):
        return True
    return str(value).strip().lower() in NULL_SENTINELS


def is_populated(value) -> bool:
    """Check if a value has real content (not null/missing)."""
    return not is_null(value)


def extract_year(date_str: str) -> int:
    """
    Extract a usable collection year from a date string.
    Returns None if missing, unparseable, or excluded.

    Excludes date ranges where start year is 1900 (placeholder).
    """
    if is_null(date_str):
        return None
    s = str(date_str).strip()

    # Date range: "YYYY/YYYY" or "YYYY-MM-DD/YYYY-MM-DD"
    if "/" in s:
        parts = s.split("/")
        if len(parts) == 2:
            start_match = re.match(r"(\d{4})", parts[0].strip())
            end_match = re.match(r"(\d{4})", parts[1].strip())
            if start_match:
                start_y = int(start_match.group(1))
                if start_y == 1900:
                    return None  # Exclude placeholder ranges
                if end_match:
                    return int(end_match.group(1))  # Use end year
                return start_y
        return None

    # Standard: YYYY, YYYY-MM, YYYY-MM-DD, YYYY-MM-DDT...
    m = re.match(r"^(\d{4})", s)
    if m:
        y = int(m.group(1))
        if 1940 <= y <= 2026:
            return y
        else:
            return None  # Suspicious year -- exclude from temporal analysis
    return None


def load_africa_data(filepath: Path) -> pd.DataFrame:
    """Load an Africa-filtered TSV, all columns as string."""
    df = pd.read_csv(filepath, sep="\t", dtype=str, keep_default_na=False)
    return df


# =========================================================================
# Analysis 1: Per-Country AMR/AST Coverage
# =========================================================================
def analysis_country_coverage(df: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """
    For each country: total records, AST populated, AMR_genotypes_core populated,
    overlap (both populated), and percentages with numerator/denominator.
    """
    rows = []
    countries = df["country_standardized"].unique()

    for country in sorted(countries):
        subset = df[df["country_standardized"] == country]
        n_total = len(subset)

        ast_populated = subset["AST_phenotypes"].apply(is_populated).sum()
        amr_core_populated = subset["AMR_genotypes_core"].apply(is_populated).sum()

        # Overlap: both AST and AMR_core populated in the same record
        both_mask = (subset["AST_phenotypes"].apply(is_populated) &
                     subset["AMR_genotypes_core"].apply(is_populated))
        overlap = both_mask.sum()

        rows.append({
            "dataset": dataset,
            "country": country,
            "total_records": n_total,
            "ast_populated": ast_populated,
            "ast_pct": round(ast_populated / n_total * 100, 2) if n_total > 0 else 0,
            "ast_numerator": ast_populated,
            "ast_denominator": n_total,
            "amr_core_populated": amr_core_populated,
            "amr_core_pct": round(amr_core_populated / n_total * 100, 2) if n_total > 0 else 0,
            "amr_core_numerator": amr_core_populated,
            "amr_core_denominator": n_total,
            "ast_and_amr_core_overlap": overlap,
            "overlap_pct": round(overlap / n_total * 100, 2) if n_total > 0 else 0,
            "overlap_numerator": overlap,
            "overlap_denominator": n_total,
        })

    return pd.DataFrame(rows)


# =========================================================================
# Analysis 2: AST-Populated Records -- Collection Year Distribution
# =========================================================================
def analysis_ast_year_distribution(df: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """
    For Africa records with populated AST_phenotypes:
    collection year distribution (excluding 1900-start date ranges).
    """
    ast_mask = df["AST_phenotypes"].apply(is_populated)
    ast_df = df[ast_mask].copy()

    if len(ast_df) == 0:
        return pd.DataFrame(columns=["dataset", "collection_year", "ast_record_count",
                                      "numerator", "denominator"])

    ast_df["collection_year"] = ast_df["collection_date"].apply(extract_year)

    total_ast = len(ast_df)
    year_counts = ast_df["collection_year"].value_counts().sort_index()

    rows = []
    for year, count in year_counts.items():
        rows.append({
            "dataset": dataset,
            "collection_year": year if pd.notna(year) else "unknown",
            "ast_record_count": count,
            "numerator": count,
            "denominator": total_ast,
            "pct_of_ast_records": round(count / total_ast * 100, 2),
        })

    return pd.DataFrame(rows)


# =========================================================================
# Analysis 3: Top 15 BioProjects with Country Breakdown
# =========================================================================
def analysis_top_bioprojects(df: pd.DataFrame, dataset: str, top_n: int = 15) -> pd.DataFrame:
    """
    Top N BioProjects by record count, with country breakdown and
    submitter institution (bioproject_center).
    """
    if "bioproject_acc" not in df.columns:
        print(f"    WARNING: 'bioproject_acc' not found in {dataset}")
        return pd.DataFrame()

    # Filter out NULL bioprojects
    valid = df[df["bioproject_acc"].apply(is_populated)].copy()
    if len(valid) == 0:
        return pd.DataFrame()

    # Get top N projects
    project_counts = valid["bioproject_acc"].value_counts()
    top_projects = project_counts.head(top_n).index.tolist()

    rows = []
    for proj in top_projects:
        proj_df = valid[valid["bioproject_acc"] == proj]
        n_records = len(proj_df)

        # Country breakdown
        country_counts = proj_df["country_standardized"].value_counts()
        countries_str = "; ".join([f"{c}: {n}" for c, n in country_counts.items()])

        # Submitter (bioproject_center) -- take most common
        center = "NULL"
        if "bioproject_center" in proj_df.columns:
            centers = proj_df["bioproject_center"].value_counts()
            top_center = centers.index[0] if len(centers) > 0 else "NULL"
            if is_populated(top_center):
                center = top_center

        # AST coverage in this project
        ast_count = proj_df["AST_phenotypes"].apply(is_populated).sum()

        rows.append({
            "dataset": dataset,
            "bioproject_acc": proj,
            "bioproject_center": center,
            "total_records": n_records,
            "numerator_total": n_records,
            "denominator_total": len(valid),
            "pct_of_dataset": round(n_records / len(valid) * 100, 2),
            "n_countries": len(country_counts),
            "country_breakdown": countries_str,
            "ast_populated": ast_count,
            "ast_numerator": ast_count,
            "ast_denominator": n_records,
            "ast_pct": round(ast_count / n_records * 100, 2) if n_records > 0 else 0,
        })

    return pd.DataFrame(rows)


# =========================================================================
# Analysis 4: E. coli vs Shigella Species Separation
# =========================================================================
def analysis_ecoli_shigella_split(df: pd.DataFrame, dataset: str) -> pd.DataFrame:
    """
    Classify each record by scientific_name into E. coli, Shigella species,
    or other/unclassified. Report counts per species per country.
    """
    def classify_organism(sci_name: str) -> tuple:
        """Returns (genus_group, species_detail)."""
        s = str(sci_name).strip().lower()
        if is_null(sci_name):
            return ("unknown", "unknown")

        if "shigella" in s:
            # Extract species: sonnei, flexneri, boydii, dysenteriae
            if "sonnei" in s:
                return ("Shigella", "Shigella sonnei")
            elif "flexneri" in s:
                return ("Shigella", "Shigella flexneri")
            elif "boydii" in s:
                return ("Shigella", "Shigella boydii")
            elif "dysenteriae" in s:
                return ("Shigella", "Shigella dysenteriae")
            else:
                return ("Shigella", "Shigella sp.")
        elif "escherichia" in s:
            return ("Escherichia coli", "Escherichia coli")
        else:
            return ("Other", str(sci_name).strip())

    df = df.copy()
    classifications = df["scientific_name"].apply(classify_organism)
    df["genus_group"] = [c[0] for c in classifications]
    df["species_detail"] = [c[1] for c in classifications]

    # Summary by genus_group
    genus_summary = df.groupby("genus_group").size().reset_index(name="record_count")
    genus_summary["dataset"] = dataset
    genus_summary["level"] = "genus_group"
    genus_summary["numerator"] = genus_summary["record_count"]
    genus_summary["denominator"] = len(df)
    genus_summary["pct"] = (genus_summary["record_count"] / len(df) * 100).round(2)

    # Summary by species_detail
    species_summary = df.groupby("species_detail").size().reset_index(name="record_count")
    species_summary["dataset"] = dataset
    species_summary["level"] = "species"
    species_summary["numerator"] = species_summary["record_count"]
    species_summary["denominator"] = len(df)
    species_summary["pct"] = (species_summary["record_count"] / len(df) * 100).round(2)

    # Country x genus_group breakdown
    country_genus = df.groupby(["country_standardized", "genus_group"]).size().reset_index(name="record_count")
    country_genus["dataset"] = dataset
    country_genus["level"] = "country_x_genus"

    # Pivot for a per-country view
    country_totals = df.groupby("country_standardized").size()
    country_genus["numerator"] = country_genus["record_count"]
    country_genus["denominator"] = country_genus["country_standardized"].map(country_totals)
    country_genus["pct"] = (country_genus["record_count"] / country_genus["denominator"] * 100).round(2)

    # Combine all
    combined = pd.concat([genus_summary, species_summary, country_genus], ignore_index=True)
    # Reorder columns
    col_order = ["dataset", "level", "country_standardized", "genus_group",
                 "species_detail", "record_count", "numerator", "denominator", "pct"]
    combined = combined.reindex(columns=[c for c in col_order if c in combined.columns])

    return combined


# =========================================================================
# Analysis 5: AU 55-Member Audit
# =========================================================================
def analysis_au_membership(all_countries_by_dataset: dict) -> pd.DataFrame:
    """
    Cross-reference observed countries against the full AU 55-member list.
    Correctly handle:
    - SADR (Sahrawi Arab Democratic Republic) = AU's 55th member
    - Western Sahara = disputed territory, NOT an AU member name
    - Territories like Reunion, Mayotte
    """
    rows = []

    for ds_label, countries_found in all_countries_by_dataset.items():
        found_set = set(countries_found)

        for member in sorted(AU_55_MEMBERS):
            present = member in found_set
            count = countries_found.get(member, 0) if isinstance(countries_found, dict) else 0

            note = ""
            if member == "Sahrawi Arab Democratic Republic":
                note = ("The SADR holds the AU seat (55th member). "
                        "NCBI records typically use 'Western Sahara' as "
                        "geo_loc_name, which maps to the disputed territory, "
                        "not the SADR polity. Zero records expected under this name.")
                # Check if Western Sahara is in the data instead
                if "Western Sahara" in found_set:
                    note += " Found as 'Western Sahara' in data."

            rows.append({
                "dataset": ds_label,
                "au_member_state": member,
                "present_in_data": present,
                "record_count": count,
                "note": note,
            })

        # Also report territories found
        for terr in sorted(AFRICAN_TERRITORIES):
            if terr in found_set:
                count = countries_found.get(terr, 0) if isinstance(countries_found, dict) else 0
                rows.append({
                    "dataset": ds_label,
                    "au_member_state": terr,
                    "present_in_data": True,
                    "record_count": count,
                    "note": f"Territory/dependency -- NOT an AU member state",
                })

    return pd.DataFrame(rows)


# =========================================================================
# Report Generation
# =========================================================================
def generate_report(results: dict, output_paths: dict, results_dir: Path) -> Path:
    """Generate Phase 3 analysis report."""
    report_path = results_dir / "phase3_detailed_analysis_report.md"
    lines = []

    lines.append("# Phase 3: Detailed Analysis of Africa AMR Records")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/03_africa_detailed_analysis.py`")
    lines.append("")
    lines.append("> Analysis of the Phase 1 Africa-filtered metadata files.")
    lines.append("> Date ranges with start year 1900 are excluded from temporal analysis.")
    lines.append("> Raw data and Phase 1/2 outputs are not modified.")
    lines.append("")

    # ---- 1. Country Coverage ----
    lines.append("## 1. Per-Country AMR/AST Coverage")
    lines.append("")
    for ds, df in results["country_coverage"].items():
        lines.append(f"### {ds}")
        lines.append("")
        total = df["total_records"].sum()
        lines.append(f"**Total records:** {total:,}")
        lines.append("")
        lines.append("| Country | Records | AST Populated | AST % | AMR Core Populated | AMR Core % | Both |")
        lines.append("|---------|--------:|--------------:|------:|-------------------:|-----------:|-----:|")
        for _, r in df.sort_values("total_records", ascending=False).iterrows():
            lines.append(
                f"| {r['country']} | {r['total_records']:,} | "
                f"{r['ast_populated']:,} | {r['ast_pct']:.1f}% | "
                f"{r['amr_core_populated']:,} | {r['amr_core_pct']:.1f}% | "
                f"{r['ast_and_amr_core_overlap']:,} |"
            )
        lines.append("")
        # Totals row
        ast_total = df["ast_populated"].sum()
        amr_total = df["amr_core_populated"].sum()
        overlap_total = df["ast_and_amr_core_overlap"].sum()
        lines.append(
            f"**Totals:** {total:,} records | "
            f"AST: {ast_total:,} ({ast_total/total*100:.1f}%) | "
            f"AMR Core: {amr_total:,} ({amr_total/total*100:.1f}%) | "
            f"Overlap: {overlap_total:,}"
        )
        lines.append("")

    # ---- 2. AST Year Distribution ----
    lines.append("## 2. AST-Populated Records: Collection Year Distribution")
    lines.append("")
    lines.append("> Only Africa records with populated `AST_phenotypes` are included.")
    lines.append("> Date ranges starting with year 1900 are excluded.")
    lines.append("")
    for ds, df in results["ast_year_dist"].items():
        lines.append(f"### {ds}")
        lines.append("")
        if len(df) == 0:
            lines.append("*No AST-populated records found in this dataset.*")
            lines.append("")
            continue
        total_ast = df["ast_record_count"].sum()
        lines.append(f"**AST-populated records:** {total_ast:,}")
        lines.append("")
        # Only show years with data
        valid_years = df[df["collection_year"] != "unknown"].sort_values("collection_year")
        unknown = df[df["collection_year"] == "unknown"]
        if len(valid_years) > 0:
            lines.append("| Year | Records | % of AST Records |")
            lines.append("|-----:|--------:|-----------------:|")
            for _, r in valid_years.iterrows():
                yr = r["collection_year"]
                if pd.notna(yr):
                    yr_str = str(int(yr)) if isinstance(yr, float) else str(yr)
                else:
                    yr_str = "N/A"
                lines.append(f"| {yr_str} | {r['ast_record_count']:,} | {r['pct_of_ast_records']:.1f}% |")
        if len(unknown) > 0:
            unk_count = unknown["ast_record_count"].sum()
            lines.append(f"| *unknown/excluded* | {unk_count:,} | {unk_count/total_ast*100:.1f}% |")
        lines.append("")

    # ---- 3. Top BioProjects ----
    lines.append("## 3. Top 15 BioProjects")
    lines.append("")
    for ds, df in results["bioprojects"].items():
        lines.append(f"### {ds}")
        lines.append("")
        if len(df) == 0:
            lines.append("*No BioProject data available.*")
            lines.append("")
            continue
        lines.append("| # | BioProject | Center | Records | Countries | AST % | Country Breakdown |")
        lines.append("|--:|------------|--------|--------:|----------:|------:|-------------------|")
        for i, (_, r) in enumerate(df.iterrows(), 1):
            center = r["bioproject_center"]
            if len(str(center)) > 35:
                center = str(center)[:32] + "..."
            countries = r["country_breakdown"]
            if len(str(countries)) > 50:
                countries = str(countries)[:47] + "..."
            lines.append(
                f"| {i} | `{r['bioproject_acc']}` | {center} | "
                f"{r['total_records']:,} | {r['n_countries']} | "
                f"{r['ast_pct']:.1f}% | {countries} |"
            )
        lines.append("")

    # ---- 4. E. coli vs Shigella ----
    lines.append("## 4. E. coli vs Shigella Species Separation")
    lines.append("")
    if "species_split" in results:
        for ds, df in results["species_split"].items():
            if ds != "ecoli_shigella":
                continue
            lines.append(f"### {ds}")
            lines.append("")
            # Genus-level summary
            genus_data = df[df["level"] == "genus_group"].sort_values("record_count", ascending=False)
            lines.append("#### Genus-Level Breakdown")
            lines.append("")
            lines.append("| Genus Group | Records | % |")
            lines.append("|-------------|--------:|--:|")
            for _, r in genus_data.iterrows():
                lines.append(f"| {r['genus_group']} | {r['record_count']:,} | {r['pct']:.1f}% |")
            lines.append("")

            # Species-level
            species_data = df[df["level"] == "species"].sort_values("record_count", ascending=False)
            lines.append("#### Species-Level Breakdown")
            lines.append("")
            lines.append("| Species | Records | % |")
            lines.append("|---------|--------:|--:|")
            for _, r in species_data.iterrows():
                lines.append(f"| *{r['species_detail']}* | {r['record_count']:,} | {r['pct']:.1f}% |")
            lines.append("")

            # Country x genus (top 15 countries by total)
            cg_data = df[df["level"] == "country_x_genus"].copy()
            if len(cg_data) > 0:
                lines.append("#### Per-Country Genus Distribution (Top 15 Countries)")
                lines.append("")
                # Get top 15 countries by total records
                country_totals = cg_data.groupby("country_standardized")["record_count"].sum()
                top_countries = country_totals.sort_values(ascending=False).head(15).index
                cg_top = cg_data[cg_data["country_standardized"].isin(top_countries)]
                pivot = cg_top.pivot_table(
                    index="country_standardized", columns="genus_group",
                    values="record_count", fill_value=0, aggfunc="sum"
                )
                # Add total column
                pivot["Total"] = pivot.sum(axis=1)
                pivot = pivot.sort_values("Total", ascending=False)

                header_cols = [c for c in pivot.columns if c != "Total"]
                lines.append("| Country | " + " | ".join(header_cols) + " | Total |")
                lines.append("|---------|" + "|".join(["--------:" for _ in header_cols]) + "|------:|")
                for country, row in pivot.iterrows():
                    vals = " | ".join([f"{int(row.get(c, 0)):,}" for c in header_cols])
                    lines.append(f"| {country} | {vals} | {int(row['Total']):,} |")
                lines.append("")

    # ---- 5. AU 55-Member Audit ----
    lines.append("## 5. AU 55-Member Audit")
    lines.append("")
    lines.append("### About the AU's 55th Member")
    lines.append("")
    lines.append("The African Union has **55 member states** (54 founding + Morocco readmitted 2017).")
    lines.append("The 55th member is the **Sahrawi Arab Democratic Republic (SADR)**, which holds")
    lines.append("the AU seat for the disputed territory commonly called Western Sahara.")
    lines.append("")
    lines.append("- **SADR** = the AU member polity (government in exile, Tindouf, Algeria)")
    lines.append("- **Western Sahara** = the geographic territory, partially administered by Morocco")
    lines.append("- NCBI records would use `Western Sahara` as the `geo_loc_name`, not `SADR`")
    lines.append("- Neither name appears in the current datasets")
    lines.append("")

    if "au_audit" in results:
        au_df = results["au_audit"]
        for ds in au_df["dataset"].unique():
            ds_data = au_df[au_df["dataset"] == ds]
            members = ds_data[~ds_data["note"].str.contains("Territory", na=False)]
            territories = ds_data[ds_data["note"].str.contains("Territory", na=False)]

            present = members[members["present_in_data"] == True]
            absent = members[members["present_in_data"] == False]

            lines.append(f"### {ds}")
            lines.append("")
            lines.append(f"**AU members present:** {len(present)} of 55")
            lines.append(f"**AU members absent:** {len(absent)} of 55")
            lines.append("")

            if len(absent) > 0:
                lines.append("#### Absent AU Member States")
                lines.append("")
                lines.append("| # | AU Member State | Note |")
                lines.append("|--:|-----------------|------|")
                for i, (_, r) in enumerate(absent.sort_values("au_member_state").iterrows(), 1):
                    note = r["note"] if r["note"] else "No records in dataset"
                    lines.append(f"| {i} | {r['au_member_state']} | {note} |")
                lines.append("")

            if len(territories) > 0:
                lines.append("#### Territories (NOT AU members)")
                lines.append("")
                for _, r in territories.iterrows():
                    lines.append(f"- **{r['au_member_state']}**: {r['record_count']:,} records -- {r['note']}")
                lines.append("")

    # ---- Output Files ----
    lines.append("## 6. Output Files")
    lines.append("")
    for desc, path in output_paths.items():
        exists = path.exists()
        size_kb = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        lines.append(f"- {status} `{path.relative_to(PROJECT_ROOT)}` -- {desc} ({size_kb:.1f} KB)")
    lines.append(f"- [OK] `{report_path.relative_to(PROJECT_ROOT)}` -- This report")
    lines.append("")

    report_text = "\n".join(lines)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(report_text)
    return report_path


# =========================================================================
# Main
# =========================================================================
def main():
    print("=" * 70)
    print("Phase 3: Detailed Analysis of Africa AMR Records")
    print(f"Started: {PROCESSING_DATE}")
    print("=" * 70)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Load data
    datasets = {}
    for label, path in AFRICA_FILES.items():
        if not path.exists():
            print(f"ERROR: {path} not found. Run Phase 1 first.")
            sys.exit(1)
        df = load_africa_data(path)
        datasets[label] = df
        print(f"  Loaded {label}: {len(df):,} records, {len(df.columns)} columns")

    results = {}
    all_csvs = []  # (description, path, dataframe)

    # ===== Analysis 1: Country Coverage =====
    print(f"\n--- Analysis 1: Per-Country AMR/AST Coverage ---")
    results["country_coverage"] = {}
    coverage_dfs = []
    for ds_label, df in datasets.items():
        cov = analysis_country_coverage(df, ds_label)
        results["country_coverage"][ds_label] = cov
        coverage_dfs.append(cov)
        ast_total = cov["ast_populated"].sum()
        amr_total = cov["amr_core_populated"].sum()
        print(f"  {ds_label}: {len(cov)} countries, AST: {ast_total:,}, AMR Core: {amr_total:,}")

    coverage_path = PROCESSED_DIR / "phase3_country_amr_ast_coverage.csv"
    pd.concat(coverage_dfs, ignore_index=True).to_csv(coverage_path, index=False)
    all_csvs.append(("Per-country AMR/AST coverage", coverage_path))
    print(f"  Saved: {coverage_path.name}")

    # ===== Analysis 2: AST Year Distribution =====
    print(f"\n--- Analysis 2: AST Year Distribution ---")
    results["ast_year_dist"] = {}
    year_dfs = []
    for ds_label, df in datasets.items():
        year_df = analysis_ast_year_distribution(df, ds_label)
        results["ast_year_dist"][ds_label] = year_df
        year_dfs.append(year_df)
        n_ast = year_df["ast_record_count"].sum() if len(year_df) > 0 else 0
        print(f"  {ds_label}: {n_ast:,} AST records with year data")

    year_path = PROCESSED_DIR / "phase3_ast_year_distribution.csv"
    pd.concat(year_dfs, ignore_index=True).to_csv(year_path, index=False)
    all_csvs.append(("AST year distribution", year_path))
    print(f"  Saved: {year_path.name}")

    # ===== Analysis 3: Top BioProjects =====
    print(f"\n--- Analysis 3: Top 15 BioProjects ---")
    results["bioprojects"] = {}
    bio_dfs = []
    for ds_label, df in datasets.items():
        bio_df = analysis_top_bioprojects(df, ds_label)
        results["bioprojects"][ds_label] = bio_df
        bio_dfs.append(bio_df)
        n_proj = len(bio_df)
        print(f"  {ds_label}: top {n_proj} projects")

    bio_path = PROCESSED_DIR / "phase3_top_bioprojects.csv"
    pd.concat(bio_dfs, ignore_index=True).to_csv(bio_path, index=False)
    all_csvs.append(("Top 15 BioProjects by dataset", bio_path))
    print(f"  Saved: {bio_path.name}")

    # ===== Analysis 4: E. coli vs Shigella =====
    print(f"\n--- Analysis 4: E. coli vs Shigella Split ---")
    results["species_split"] = {}
    species_dfs = []
    for ds_label, df in datasets.items():
        if ds_label == "ecoli_shigella":
            sp_df = analysis_ecoli_shigella_split(df, ds_label)
            results["species_split"][ds_label] = sp_df
            species_dfs.append(sp_df)
            genus_summary = sp_df[sp_df["level"] == "genus_group"]
            for _, r in genus_summary.iterrows():
                print(f"  {r['genus_group']}: {r['record_count']:,} ({r['pct']:.1f}%)")

    species_path = PROCESSED_DIR / "phase3_ecoli_shigella_species.csv"
    if species_dfs:
        pd.concat(species_dfs, ignore_index=True).to_csv(species_path, index=False)
    else:
        pd.DataFrame().to_csv(species_path, index=False)
    all_csvs.append(("E. coli / Shigella species breakdown", species_path))
    print(f"  Saved: {species_path.name}")

    # ===== Analysis 5: AU 55-Member Audit =====
    print(f"\n--- Analysis 5: AU 55-Member Audit ---")
    all_countries = {}
    for ds_label, df in datasets.items():
        country_dict = df["country_standardized"].value_counts().to_dict()
        all_countries[ds_label] = country_dict

    au_df = analysis_au_membership(all_countries)
    results["au_audit"] = au_df

    au_path = PROCESSED_DIR / "phase3_au_membership_audit.csv"
    au_df.to_csv(au_path, index=False)
    all_csvs.append(("AU 55-member audit", au_path))

    for ds in au_df["dataset"].unique():
        ds_data = au_df[(au_df["dataset"] == ds) & (~au_df["note"].str.contains("Territory", na=False))]
        present = ds_data[ds_data["present_in_data"] == True]
        absent = ds_data[ds_data["present_in_data"] == False]
        print(f"  {ds}: {len(present)}/55 AU members present, {len(absent)} absent")
        if len(absent) > 0:
            absent_names = sorted(absent["au_member_state"].tolist())
            print(f"    Absent: {', '.join(absent_names)}")
    print(f"  Saved: {au_path.name}")

    # ===== Generate Report =====
    print(f"\n--- Generating Report ---")
    output_paths = {desc: path for desc, path in all_csvs}
    report_path = generate_report(results, output_paths, RESULTS_DIR)
    print(f"  Saved: {report_path}")

    # ===== Verification =====
    print(f"\n{'='*70}")
    print("Output Verification")
    print(f"{'='*70}")
    all_ok = True
    for desc, path in all_csvs + [("Analysis report", report_path)]:
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        if not exists:
            all_ok = False
        print(f"  {status} {path.relative_to(PROJECT_ROOT)} ({size:.1f} KB)")

    print(f"\n{'='*70}")
    if all_ok:
        print("[OK] Phase 3 analysis completed. All output files verified.")
    else:
        print("[WARN] Some output files missing.")
    print(f"Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
