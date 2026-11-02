#!/usr/bin/env python3
"""
06_species_geography_ast_audit.py
==================================
Africa AMR -- Focused audit: Klebsiella species, geography parsing,
target_creation_date, and AST record extraction.

1. Klebsiella species breakdown + K. pneumoniae-only counts
2. Country parsing audit (geo_loc_name -> country_standardized mapping)
3. target_creation_date analysis (records created after 2026-08-24)
4. AST records extraction with selected columns
5. All counts with numerator/denominator

Does NOT modify raw files or existing outputs.

Usage:
    python scripts/06_species_geography_ast_audit.py
"""

import sys
import re
from datetime import datetime, date
from pathlib import Path

import pandas as pd
import numpy as np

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

# Countries requiring careful substring-matching audit
FOCUS_COUNTRIES = [
    "Guinea", "Guinea-Bissau", "Equatorial Guinea",  # vs Papua New Guinea
    "Niger", "Nigeria",
    "Congo", "Democratic Republic of the Congo",
    "Sudan", "South Sudan",
    "Sao Tome and Principe",
    "Reunion", "Mayotte",
]

CUTOFF_DATE = date(2026, 8, 24)


def is_null(value) -> bool:
    if pd.isna(value):
        return True
    return str(value).strip().lower() in NULL_SENTINELS


def is_populated(value) -> bool:
    return not is_null(value)


def extract_year(date_str: str):
    """Extract year, excluding 1900-start ranges and out-of-range."""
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


def parse_date_safe(date_str: str):
    """Parse a date string to a date object, return None on failure."""
    if is_null(date_str):
        return None
    s = str(date_str).strip()
    for fmt in ("%Y-%m-%d", "%Y-%m-%dT%H:%M:%SZ", "%Y-%m-%dT%H:%M:%S",
                "%Y-%m-%d %H:%M:%S", "%m/%d/%Y", "%Y/%m/%d"):
        try:
            return datetime.strptime(s, fmt).date()
        except ValueError:
            continue
    return None


def main():
    print("=" * 70)
    print("Phase 5: Species, Geography, Creation Date & AST Audit")
    print(f"Started: {PROCESSING_DATE}")
    print("=" * 70)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # Load datasets
    datasets = {}
    for label, path in AFRICA_FILES.items():
        if not path.exists():
            print(f"ERROR: {path} not found")
            sys.exit(1)
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        datasets[label] = df
        print(f"  Loaded {label}: {len(df):,} records")

    output_files = []

    # =================================================================
    # 1. Klebsiella Species Breakdown
    # =================================================================
    print(f"\n--- 1. Klebsiella Species Breakdown ---")

    kleb_df = datasets["klebsiella"]
    kleb_total = len(kleb_df)

    # Full species breakdown
    species_counts = kleb_df["scientific_name"].value_counts()
    species_rows = []
    for species, count in species_counts.items():
        # Classify into species groups
        s_lower = str(species).lower()
        if "pneumoniae" in s_lower:
            group = "K. pneumoniae (sensu lato)"
        elif "variicola" in s_lower:
            group = "K. variicola"
        elif "quasipneumoniae" in s_lower:
            group = "K. quasipneumoniae"
        elif "aerogenes" in s_lower:
            group = "K. aerogenes"
        elif "oxytoca" in s_lower:
            group = "K. oxytoca"
        else:
            group = "Other Klebsiella"

        # AST count for this species
        sp_mask = kleb_df["scientific_name"] == species
        ast_count = kleb_df[sp_mask]["AST_phenotypes"].apply(is_populated).sum()

        species_rows.append({
            "scientific_name": species,
            "species_group": group,
            "record_count": count,
            "numerator": count,
            "denominator": kleb_total,
            "pct": round(count / kleb_total * 100, 2),
            "ast_populated": ast_count,
            "ast_numerator": ast_count,
            "ast_denominator": count,
            "ast_pct": round(ast_count / count * 100, 2) if count else 0,
        })

    species_df = pd.DataFrame(species_rows)
    species_path = PROCESSED_DIR / "phase5_klebsiella_species_breakdown.csv"
    species_df.to_csv(species_path, index=False)
    output_files.append(("Klebsiella species breakdown", species_path))

    # Print summary
    for _, r in species_df.iterrows():
        print(f"  {r['scientific_name']}: {r['record_count']:,} ({r['pct']}%) | AST: {r['ast_populated']}")

    # K. pneumoniae sensu lato totals
    kp_mask = kleb_df["scientific_name"].str.lower().str.contains("pneumoniae", na=False)
    kp_total = kp_mask.sum()
    kp_ast = kleb_df[kp_mask]["AST_phenotypes"].apply(is_populated).sum()
    print(f"\n  K. pneumoniae (all subtypes): {kp_total:,} / {kleb_total:,} = {kp_total/kleb_total*100:.1f}%")
    print(f"  K. pneumoniae AST populated: {kp_ast}")

    # K. pneumoniae country coverage
    kp_country_rows = []
    kp_df = kleb_df[kp_mask]
    for country in sorted(kp_df["country_standardized"].unique()):
        sub = kp_df[kp_df["country_standardized"] == country]
        n = len(sub)
        ast = sub["AST_phenotypes"].apply(is_populated).sum()
        amr = sub["AMR_genotypes_core"].apply(is_populated).sum()
        both = (sub["AST_phenotypes"].apply(is_populated) &
                sub["AMR_genotypes_core"].apply(is_populated)).sum()
        kp_country_rows.append({
            "species_filter": "K. pneumoniae (sensu lato)",
            "country": country,
            "total_records": n, "numerator": n, "denominator": kp_total,
            "pct": round(n / kp_total * 100, 2),
            "ast_populated": ast, "ast_numerator": ast, "ast_denominator": n,
            "ast_pct": round(ast / n * 100, 2) if n else 0,
            "amr_core_populated": amr, "amr_core_numerator": amr, "amr_core_denominator": n,
            "overlap": both, "overlap_numerator": both, "overlap_denominator": n,
        })
    kp_country_df = pd.DataFrame(kp_country_rows)
    kp_path = PROCESSED_DIR / "phase5_kpneumoniae_country_coverage.csv"
    kp_country_df.to_csv(kp_path, index=False)
    output_files.append(("K. pneumoniae country coverage", kp_path))
    print(f"  Saved: {species_path.name}, {kp_path.name}")

    # =================================================================
    # 2. Country Parsing Audit
    # =================================================================
    print(f"\n--- 2. Country Parsing Audit ---")

    geo_audit_rows = []

    for ds_label, df in datasets.items():
        # Get unique geo_loc_name -> country_standardized mappings
        geo_map = df.groupby(["geo_loc_name", "country_standardized"]).size().reset_index(name="record_count")

        for _, r in geo_map.iterrows():
            raw_geo = r["geo_loc_name"]
            std_country = r["country_standardized"]
            count = r["record_count"]

            # Flag focus countries
            is_focus = False
            focus_reason = ""
            raw_lower = str(raw_geo).lower()

            # Check for potentially confusing substrings
            if "guinea" in raw_lower:
                is_focus = True
                if "papua" in raw_lower:
                    focus_reason = "ALERT: Papua New Guinea detected in Africa file!"
                elif "equatorial" in raw_lower:
                    focus_reason = "Equatorial Guinea (correct if Africa)"
                elif "bissau" in raw_lower or "guinea-bissau" in raw_lower:
                    focus_reason = "Guinea-Bissau (correct if Africa)"
                else:
                    focus_reason = "Guinea (check: not Papua New Guinea)"

            if "niger" in raw_lower:
                is_focus = True
                if std_country == "Niger":
                    focus_reason = "Niger (check: not Nigeria substring)"
                elif std_country == "Nigeria":
                    focus_reason = "Nigeria (correct)"

            if "congo" in raw_lower:
                is_focus = True
                if "democratic" in raw_lower or "drc" in raw_lower:
                    focus_reason = "DRC (Democratic Republic)"
                else:
                    focus_reason = "Congo (Republic) -- not DRC"

            if "sudan" in raw_lower:
                is_focus = True
                if "south" in raw_lower:
                    focus_reason = "South Sudan (distinct from Sudan)"
                else:
                    focus_reason = "Sudan (check: not South Sudan)"

            if "sao tome" in raw_lower or "principe" in raw_lower:
                is_focus = True
                focus_reason = "Sao Tome and Principe"

            if "reunion" in raw_lower or "mayotte" in raw_lower:
                is_focus = True
                focus_reason = "Territory (not AU member)"

            geo_audit_rows.append({
                "dataset": ds_label,
                "geo_loc_name_raw": raw_geo,
                "country_standardized": std_country,
                "record_count": count,
                "numerator": count,
                "denominator": len(df),
                "is_focus_country": is_focus,
                "focus_reason": focus_reason,
            })

    geo_audit_df = pd.DataFrame(geo_audit_rows)
    geo_path = PROCESSED_DIR / "phase5_country_parsing_audit.csv"
    geo_audit_df.to_csv(geo_path, index=False)
    output_files.append(("Country parsing audit", geo_path))

    # Print focus countries
    focus_df = geo_audit_df[geo_audit_df["is_focus_country"]].sort_values(
        ["country_standardized", "dataset", "record_count"], ascending=[True, True, False]
    )
    print(f"  Total unique geo_loc_name -> country mappings: {len(geo_audit_df)}")
    print(f"  Focus-country mappings: {len(focus_df)}")
    print()

    # Check for Papua New Guinea
    png_rows = geo_audit_df[geo_audit_df["geo_loc_name_raw"].str.lower().str.contains("papua", na=False)]
    if len(png_rows) > 0:
        print("  *** ALERT: Papua New Guinea found in Africa file! ***")
        for _, r in png_rows.iterrows():
            print(f"    {r['dataset']}: '{r['geo_loc_name_raw']}' -> {r['country_standardized']} ({r['record_count']} rows)")
    else:
        print("  Papua New Guinea: NOT found in Africa files (correct)")

    # Print focus country summary table
    print()
    for country in sorted(focus_df["country_standardized"].unique()):
        c_rows = focus_df[focus_df["country_standardized"] == country]
        total = c_rows["record_count"].sum()
        n_raw = len(c_rows)
        print(f"  {country}: {total:,} records from {n_raw} raw geo_loc_name variants")
        for _, r in c_rows.head(5).iterrows():
            print(f"    [{r['dataset']}] '{r['geo_loc_name_raw']}' -> {r['record_count']}")

    print(f"\n  Saved: {geo_path.name}")

    # =================================================================
    # 3. target_creation_date Analysis
    # =================================================================
    print(f"\n--- 3. target_creation_date Analysis ---")

    creation_rows = []
    for ds_label, df in datasets.items():
        col = "target_creation_date"
        if col not in df.columns:
            print(f"  {ds_label}: '{col}' column NOT found")
            creation_rows.append({
                "dataset": ds_label, "metric": "column_exists",
                "value": "No", "count": 0, "numerator": 0, "denominator": len(df),
            })
            continue

        total = len(df)
        null_count = df[col].apply(is_null).sum()
        populated = total - null_count

        # Parse dates
        parsed = df[col].apply(parse_date_safe)
        valid_dates = parsed.dropna()
        n_parseable = len(valid_dates)
        n_unparseable = populated - n_parseable

        # Count after cutoff
        after_cutoff = (valid_dates >= CUTOFF_DATE).sum()
        before_cutoff = (valid_dates < CUTOFF_DATE).sum()

        # Date range
        min_date = valid_dates.min() if n_parseable > 0 else None
        max_date = valid_dates.max() if n_parseable > 0 else None

        creation_rows.append({
            "dataset": ds_label, "metric": "total_records",
            "value": str(total), "count": total,
            "numerator": total, "denominator": total,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": "target_creation_date_null",
            "value": str(null_count), "count": null_count,
            "numerator": null_count, "denominator": total,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": "target_creation_date_populated",
            "value": str(populated), "count": populated,
            "numerator": populated, "denominator": total,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": "target_creation_date_parseable",
            "value": str(n_parseable), "count": n_parseable,
            "numerator": n_parseable, "denominator": populated,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": f"created_after_{CUTOFF_DATE.isoformat()}",
            "value": str(after_cutoff), "count": after_cutoff,
            "numerator": after_cutoff, "denominator": n_parseable,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": f"created_on_or_before_{CUTOFF_DATE.isoformat()}",
            "value": str(before_cutoff), "count": before_cutoff,
            "numerator": before_cutoff, "denominator": n_parseable,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": "earliest_target_creation_date",
            "value": str(min_date) if min_date else "N/A", "count": 0,
            "numerator": 0, "denominator": 0,
        })
        creation_rows.append({
            "dataset": ds_label, "metric": "latest_target_creation_date",
            "value": str(max_date) if max_date else "N/A", "count": 0,
            "numerator": 0, "denominator": 0,
        })

        print(f"  {ds_label}:")
        print(f"    Total: {total:,} | Populated: {populated:,} | Null: {null_count}")
        print(f"    Parseable dates: {n_parseable:,}")
        print(f"    Range: {min_date} to {max_date}")
        print(f"    Created AFTER {CUTOFF_DATE}: {after_cutoff:,} ({after_cutoff/n_parseable*100:.1f}%)")
        print(f"    Created ON/BEFORE {CUTOFF_DATE}: {before_cutoff:,} ({before_cutoff/n_parseable*100:.1f}%)")

    creation_df = pd.DataFrame(creation_rows)
    creation_path = PROCESSED_DIR / "phase5_creation_date_audit.csv"
    creation_df.to_csv(creation_path, index=False)
    output_files.append(("target_creation_date audit", creation_path))
    print(f"  Saved: {creation_path.name}")

    # =================================================================
    # 4. AST Records Extraction
    # =================================================================
    print(f"\n--- 4. AST Records Extraction ---")

    ast_extract_rows = []
    for ds_label, df in datasets.items():
        ast_mask = df["AST_phenotypes"].apply(is_populated)
        ast_df = df[ast_mask].copy()

        if len(ast_df) == 0:
            print(f"  {ds_label}: 0 AST records")
            continue

        for _, row in ast_df.iterrows():
            year = extract_year(row["collection_date"])
            ast_extract_rows.append({
                "dataset": ds_label,
                "biosample_acc": row["biosample_acc"],
                "bioproject_acc": row.get("bioproject_acc", ""),
                "country_standardized": row["country_standardized"],
                "scientific_name": row["scientific_name"],
                "collection_date_raw": row["collection_date"],
                "collection_year": year if year is not None else "",
                "number_drugs_tested": row.get("number_drugs_tested", ""),
                "number_drugs_resistant": row.get("number_drugs_resistant", ""),
                "number_drugs_susceptible": row.get("number_drugs_susceptible", ""),
                "number_drugs_intermediate": row.get("number_drugs_intermediate", ""),
                "AST_phenotypes": row["AST_phenotypes"],
            })

        print(f"  {ds_label}: {len(ast_df)} AST records extracted")

    ast_extract_df = pd.DataFrame(ast_extract_rows)
    ast_path = PROCESSED_DIR / "phase5_ast_records_extracted.tsv"
    ast_extract_df.to_csv(ast_path, sep="\t", index=False)
    output_files.append(("AST records extraction", ast_path))
    print(f"  Total: {len(ast_extract_df)} AST records")

    # Verify: drug-test columns
    for col in ["number_drugs_tested", "number_drugs_resistant", "number_drugs_susceptible"]:
        nonzero = (ast_extract_df[col].astype(str).str.strip() != "0").sum()
        populated = ast_extract_df[col].apply(is_populated).sum()
        print(f"  {col}: {populated} populated, {nonzero} non-zero")

    print(f"  Saved: {ast_path.name}")

    # =================================================================
    # Report
    # =================================================================
    print(f"\n--- Generating Report ---")
    report_path = RESULTS_DIR / "phase5_audit_report.md"
    lines = []

    lines.append("# Phase 5: Species, Geography, Creation Date & AST Audit")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/06_species_geography_ast_audit.py`")
    lines.append("")

    # ---- 1. Klebsiella Species ----
    lines.append("## 1. Klebsiella Species Breakdown")
    lines.append("")
    lines.append(f"**Total Klebsiella Africa records:** {kleb_total:,}")
    lines.append("")
    lines.append("| Scientific Name | Count | % | AST Populated | AST % |")
    lines.append("|-----------------|------:|--:|--------------:|------:|")
    for _, r in species_df.sort_values("record_count", ascending=False).iterrows():
        lines.append(
            f"| *{r['scientific_name']}* | {r['record_count']:,} | {r['pct']}% | "
            f"{r['ast_populated']} | {r['ast_pct']}% |"
        )
    lines.append("")

    # Group summary
    groups = species_df.groupby("species_group").agg(
        records=("record_count", "sum"), ast=("ast_populated", "sum")
    ).sort_values("records", ascending=False)
    lines.append("### Species Group Summary")
    lines.append("")
    lines.append("| Group | Records | % | AST |")
    lines.append("|-------|--------:|--:|----:|")
    for grp, r in groups.iterrows():
        lines.append(f"| {grp} | {r['records']:,} | {r['records']/kleb_total*100:.1f}% | {r['ast']} |")
    lines.append("")

    lines.append(f"### K. pneumoniae (sensu lato) Detail")
    lines.append("")
    lines.append(f"- Total: **{kp_total:,}** records ({kp_total/kleb_total*100:.1f}% of all Klebsiella)")
    lines.append(f"- AST populated: **{kp_ast}**")
    lines.append(f"- Countries: {len(kp_country_df)}")
    lines.append("")

    # ---- 2. Country Parsing Audit ----
    lines.append("## 2. Country Parsing Audit")
    lines.append("")
    lines.append(f"Total unique `geo_loc_name` -> `country_standardized` mappings: {len(geo_audit_df)}")
    lines.append("")

    if len(png_rows) > 0:
        lines.append("> [!CAUTION]")
        lines.append("> **Papua New Guinea detected in Africa-filtered file!** Manual review required.")
        lines.append("")
    else:
        lines.append("> [!NOTE]")
        lines.append("> Papua New Guinea: **NOT found** in Africa files. Substring filtering is correct.")
        lines.append("")

    lines.append("### Focus Countries: Raw geo_loc_name -> Standardized Mapping")
    lines.append("")
    lines.append("The following countries require careful parsing due to substring overlap ")
    lines.append("(e.g., Guinea vs Papua New Guinea, Niger vs Nigeria).")
    lines.append("")

    for country in sorted(focus_df["country_standardized"].unique()):
        c_rows = focus_df[focus_df["country_standardized"] == country]
        total = c_rows["record_count"].sum()
        lines.append(f"#### {country} ({total:,} records)")
        lines.append("")
        lines.append("| Dataset | Raw `geo_loc_name` | Records | Reason |")
        lines.append("|---------|-------------------|--------:|--------|")
        for _, r in c_rows.sort_values("record_count", ascending=False).iterrows():
            raw = r["geo_loc_name_raw"]
            if len(str(raw)) > 55:
                raw = str(raw)[:52] + "..."
            lines.append(f"| {r['dataset']} | `{raw}` | {r['record_count']} | {r['focus_reason']} |")
        lines.append("")

    # ---- 3. target_creation_date ----
    lines.append("## 3. target_creation_date Analysis")
    lines.append("")
    lines.append(f"**Cutoff date:** {CUTOFF_DATE.isoformat()} (24 August 2026)")
    lines.append("")
    lines.append("| Metric | E. coli/Shigella | Klebsiella |")
    lines.append("|--------|:----------------:|:----------:|")

    for metric in ["total_records", "target_creation_date_populated",
                    "target_creation_date_null", "target_creation_date_parseable",
                    f"created_after_{CUTOFF_DATE.isoformat()}",
                    f"created_on_or_before_{CUTOFF_DATE.isoformat()}",
                    "earliest_target_creation_date", "latest_target_creation_date"]:
        ec_row = creation_df[(creation_df["dataset"] == "ecoli_shigella") & (creation_df["metric"] == metric)]
        kl_row = creation_df[(creation_df["dataset"] == "klebsiella") & (creation_df["metric"] == metric)]
        ec_val = ec_row["value"].iloc[0] if len(ec_row) > 0 else "N/A"
        kl_val = kl_row["value"].iloc[0] if len(kl_row) > 0 else "N/A"
        # Format large numbers
        try:
            ec_n = int(ec_val)
            ec_val = f"{ec_n:,}"
        except (ValueError, TypeError):
            pass
        try:
            kl_n = int(kl_val)
            kl_val = f"{kl_n:,}"
        except (ValueError, TypeError):
            pass
        label = metric.replace("_", " ").replace(CUTOFF_DATE.isoformat(), str(CUTOFF_DATE))
        lines.append(f"| {label} | {ec_val} | {kl_val} |")
    lines.append("")

    lines.append("> Records created after the cutoff may not have been available when ")
    lines.append("> a preprint's analysis was conducted. Use this count to compare dataset ")
    lines.append("> snapshots and assess growth since a publication date.")
    lines.append("")

    # ---- 4. AST Extraction ----
    lines.append("## 4. AST Records Extraction")
    lines.append("")
    lines.append(f"**Total AST records extracted:** {len(ast_extract_df)}")
    lines.append("")
    lines.append("| Dataset | AST Records | With Year | With Drugs Tested > 0 |")
    lines.append("|---------|:-----------:|:---------:|:---------------------:|")
    for ds in ["ecoli_shigella", "klebsiella"]:
        sub = ast_extract_df[ast_extract_df["dataset"] == ds]
        n = len(sub)
        with_year = (sub["collection_year"].astype(str).str.strip() != "").sum()
        drugs_tested = (sub["number_drugs_tested"].astype(str).str.strip() != "0").sum()
        lines.append(f"| {ds} | {n} | {with_year} | {drugs_tested} |")
    lines.append("")

    lines.append("### Columns in Extracted File")
    lines.append("")
    lines.append("| Column | Description |")
    lines.append("|--------|-------------|")
    lines.append("| `biosample_acc` | NCBI BioSample accession |")
    lines.append("| `bioproject_acc` | NCBI BioProject accession |")
    lines.append("| `country_standardized` | Standardized country name |")
    lines.append("| `scientific_name` | Full organism name |")
    lines.append("| `collection_date_raw` | Original collection date string |")
    lines.append("| `collection_year` | Extracted year (blank if missing/excluded) |")
    lines.append("| `number_drugs_tested` | Number of antibiotics tested |")
    lines.append("| `number_drugs_resistant` | Number showing resistance |")
    lines.append("| `number_drugs_susceptible` | Number showing susceptibility |")
    lines.append("| `number_drugs_intermediate` | Number with intermediate result |")
    lines.append("| `AST_phenotypes` | Full AST phenotype string |")
    lines.append("")

    # ---- Output Files ----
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

    # =================================================================
    # Verification
    # =================================================================
    print(f"\n{'='*70}")
    print("Output Verification")
    print(f"{'='*70}")
    all_ok = True
    for desc, path in output_files:
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        if not exists:
            all_ok = False
        print(f"  {status} {path.relative_to(PROJECT_ROOT)} ({size:.1f} KB)")

    if all_ok:
        print(f"\n[OK] Phase 5 completed. All outputs verified.")
    else:
        print(f"\n[WARN] Some outputs missing.")
    print(f"Finished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
