#!/usr/bin/env python3
"""
01_africa_metadata_filter.py
============================
Africa AMR Genomic Surveillance Equity Atlas -- Metadata Filtering Pipeline

Reads NCBI Pathogen Detection metadata TSV files from data/raw/,
identifies records associated with African countries, performs a
metadata quality audit, and saves filtered outputs to data/processed/.

Usage:
    python scripts/01_africa_metadata_filter.py

Author:Muhammad Azeem ( Africa AMR Research Project )
Date: 2026-10-13
"""

import os
import sys
import glob
import csv
import hashlib
from datetime import datetime
from pathlib import Path
from collections import Counter, OrderedDict

import pandas as pd
import numpy as np

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
RESULTS_DIR = PROJECT_ROOT / "results"

# Column mapping -- derived from actual NCBI Pathogen Detection schema
# These are the exact column names found in the input files.
COLUMN_MAP = {
    "label": "#label",                     # Composite label with identifiers
    "isolate_identifiers": "isolate_identifiers",
    "biosample_acc": "biosample_acc",
    "bioproject_acc": "bioproject_acc",
    "asm_acc": "asm_acc",
    "geo_loc_name": "geo_loc_name",        # Primary geographic field
    "collection_date": "collection_date",
    "host": "host",
    "host_disease": "host_disease",
    "isolation_source": "isolation_source",
    "scientific_name": "scientific_name",
    "source_type": "source_type",
    "strain": "strain",
    "serovar": "serovar",
    "lat_lon": "lat_lon",
    "AST_phenotypes": "AST_phenotypes",
    "AMR_genotypes": "AMR_genotypes",
    "AMR_genotypes_core": "AMR_genotypes_core",
    "number_amr_genes": "number_amr_genes",
    "number_core_amr_genes": "number_core_amr_genes",
    "number_drugs_resistant": "number_drugs_resistant",
    "number_drugs_tested": "number_drugs_tested",
    "number_drugs_intermediate": "number_drugs_intermediate",
    "number_drugs_susceptible": "number_drugs_susceptible",
    "number_stress_genes": "number_stress_genes",
    "stress_genotypes": "stress_genotypes",
    "number_virulence_genes": "number_virulence_genes",
    "virulence_genotypes": "virulence_genotypes",
    "sample_name": "sample_name",
    "target_creation_date": "target_creation_date",
}

# Metadata fields to audit for completeness
AUDIT_FIELDS = [
    "geo_loc_name", "collection_date", "host", "host_disease",
    "isolation_source", "scientific_name", "source_type",
    "AST_phenotypes", "AMR_genotypes", "AMR_genotypes_core",
    "number_amr_genes", "number_drugs_tested", "strain", "serovar",
    "lat_lon",
]

# NULL-like sentinel values used by NCBI Pathogen Detection
# All values are lowercase — is_null() lowercases before comparison
NULL_SENTINELS = {
    "null", "", "missing", "not collected", "not applicable",
    "not determined", "not provided", "na", "n/a", "none",
    "unknown", "not available",
}


# ---------------------------------------------------------------------------
# African Countries -- Comprehensive reference list
# ---------------------------------------------------------------------------
# All 54 AU member states plus common name variants, historical names,
# and overseas territories geographically in Africa.

AFRICAN_COUNTRIES = {
    # Standard names (54 African Union members + disputed/dependent)
    "Algeria",
    "Angola",
    "Benin",
    "Botswana",
    "Burkina Faso",
    "Burundi",
    "Cabo Verde",
    "Cameroon",
    "Central African Republic",
    "Chad",
    "Comoros",
    "Congo",                          # Republic of the Congo
    "Cote d'Ivoire",
    "Democratic Republic of the Congo",
    "Djibouti",
    "Egypt",
    "Equatorial Guinea",
    "Eritrea",
    "Eswatini",
    "Ethiopia",
    "Gabon",
    "Gambia",
    "Ghana",
    "Guinea",
    "Guinea-Bissau",
    "Kenya",
    "Lesotho",
    "Liberia",
    "Libya",
    "Madagascar",
    "Malawi",
    "Mali",
    "Mauritania",
    "Mauritius",
    "Morocco",
    "Mozambique",
    "Namibia",
    "Niger",
    "Nigeria",
    "Rwanda",
    "Sao Tome and Principe",
    "Senegal",
    "Seychelles",
    "Sierra Leone",
    "Somalia",
    "South Africa",
    "South Sudan",
    "Sudan",
    "Tanzania",
    "Togo",
    "Tunisia",
    "Uganda",
    "Zambia",
    "Zimbabwe",
    # Dependent/overseas territories geographically in Africa
    "Reunion",
    "Mayotte",
    "Western Sahara",
    "Saint Helena",
    "Canary Islands",   # Spain, but geographically Africa
    "Ceuta",
    "Melilla",
    "Madeira",
}

# Aliases -> standard name mapping (lowercase key -> standard name)
AFRICAN_COUNTRY_ALIASES = {
    "cape verde": "Cabo Verde",
    "ivory coast": "Cote d'Ivoire",
    "cote d'ivoire": "Cote d'Ivoire",
    "cote d ivoire": "Cote d'Ivoire",
    "côte d'ivoire": "Cote d'Ivoire",
    "democratic republic of congo": "Democratic Republic of the Congo",
    "dem. rep. congo": "Democratic Republic of the Congo",
    "dr congo": "Democratic Republic of the Congo",
    "drc": "Democratic Republic of the Congo",
    "republic of the congo": "Congo",
    "rep. of the congo": "Congo",
    "congo-brazzaville": "Congo",
    "congo-kinshasa": "Democratic Republic of the Congo",
    "swaziland": "Eswatini",
    "the gambia": "Gambia",
    "united republic of tanzania": "Tanzania",
    "la reunion": "Reunion",
    "réunion": "Reunion",
    "são tomé and príncipe": "Sao Tome and Principe",
    "sao tome & principe": "Sao Tome and Principe",
    "st. helena": "Saint Helena",
    "saint helena, ascension and tristan da cunha": "Saint Helena",
    "somaliland": "Somalia",
    "south sudan": "South Sudan",
    "guinee": "Guinea",
    "guinée": "Guinea",
    "libya": "Libya",
    "libyan arab jamahiriya": "Libya",
}

# Build a fast lookup: lowercase standard name -> standard name
_AFRICAN_LOOKUP = {}
for name in AFRICAN_COUNTRIES:
    _AFRICAN_LOOKUP[name.lower()] = name
for alias, standard in AFRICAN_COUNTRY_ALIASES.items():
    _AFRICAN_LOOKUP[alias.lower()] = standard


# Countries that are NOT in Africa but whose names are substrings of, or
# could be confused with, African country names. We must avoid matching these.
NON_AFRICAN_CONFUSABLES = {
    "guinea": {
        # "Guinea" alone -> Africa, but these are NOT African:
        "papua new guinea",
        "equatorial guinea",  # This IS African but handled separately
    },
    "niger": {
        # "Niger" alone -> Africa, but "Nigeria" is separate
    },
    "georgia": set(),  # Country in Caucasus, not Africa
    "jordan": set(),    # Middle East
}


def extract_country_from_geo(geo_loc_name: str) -> tuple:
    """
    Parse the NCBI geo_loc_name field to extract a country name.

    NCBI format: "Country" or "Country: Region" or "Country: Region: City"
    Some records use comma-delimited formats: "Country, Region, City"

    Returns:
        (country_part, standardized_name, classification)
        where classification is 'Africa', 'Non-Africa', or 'Uncertain'
    """
    if not geo_loc_name or geo_loc_name.strip().lower() in NULL_SENTINELS:
        return ("", "", "Uncertain")

    raw = geo_loc_name.strip()

    # Values that are clearly not geographic locations
    NON_GEO_VALUES = {
        "outpatient", "inpatient", "restricted access",
        "laboratory", "hospital", "clinic",
    }
    if raw.lower() in NON_GEO_VALUES:
        return (raw, "", "Uncertain")

    # Extract the country part (before the first colon)
    # NCBI standard is colon-delimited
    country_part = raw.split(":")[0].strip()

    # Some entries use comma-delimited format (e.g., "Germany, , Tübingen")
    # Only fall back to comma if no colon was found and commas exist
    if ":" not in raw and "," in country_part:
        country_part = country_part.split(",")[0].strip()

    if not country_part:
        return (raw, "", "Uncertain")

    country_lower = country_part.lower()

    # --- Handle multi-country entries (e.g., "France and Algeria") ---
    if " and " in country_lower:
        # Check if ANY part is African -- classify as Uncertain for manual review
        parts = [p.strip() for p in country_lower.split(" and ")]
        has_african = any(p in _AFRICAN_LOOKUP for p in parts)
        has_non_african = any(p not in _AFRICAN_LOOKUP for p in parts)
        if has_african and has_non_african:
            return (country_part, "", "Uncertain")
        elif has_african:
            # Both parts are African -- use the first one
            standard = _AFRICAN_LOOKUP[parts[0]]
            return (country_part, standard, "Africa")

    # --- Exact match against African lookup ---
    if country_lower in _AFRICAN_LOOKUP:
        standard = _AFRICAN_LOOKUP[country_lower]

        # Special handling: "Guinea" must not match if the FULL raw string
        # indicates "Papua New Guinea" or similar
        if country_lower == "guinea":
            raw_lower = raw.lower()
            if "papua" in raw_lower:
                return (country_part, "", "Non-Africa")

        return (country_part, standard, "Africa")

    # --- Check if it's "Papua New Guinea" (common in NCBI data) ---
    if country_lower in ("papua new guinea",):
        return (country_part, "", "Non-Africa")

    # --- It's not an exact African match -- it's Non-Africa ---
    # We only classify as Uncertain if the field is present but
    # cannot be parsed confidently
    if country_part and country_lower not in NULL_SENTINELS:
        return (country_part, "", "Non-Africa")

    return (country_part, "", "Uncertain")


def is_null(value) -> bool:
    """Check if a value is effectively null/missing in NCBI metadata."""
    if pd.isna(value):
        return True
    if str(value).strip().lower() in NULL_SENTINELS:
        return True
    return False


# ---------------------------------------------------------------------------
# File discovery
# ---------------------------------------------------------------------------

def discover_metadata_files(raw_dir: Path) -> list:
    """
    Discover NCBI Pathogen Detection metadata TSV files in the raw directory.

    Returns list of (filepath, dataset_label) tuples.
    """
    patterns = ["*.tsv", "*.tsv.gz", "*.tab", "*.metadata.tsv"]
    found = set()
    for pattern in patterns:
        for p in raw_dir.glob(pattern):
            found.add(p)

    if not found:
        raise FileNotFoundError(
            f"No metadata TSV files found in {raw_dir}. "
            f"Expected NCBI Pathogen Detection .tsv files."
        )

    # Classify files by organism based on NCBI PDG accession numbers
    # or by inspecting the scientific_name column
    results = []
    for fpath in sorted(found):
        results.append(fpath)

    return results


def classify_dataset(filepath: Path, sample_size: int = 100) -> str:
    """
    Determine the dataset type (ecoli_shigella or klebsiella) by sampling
    the scientific_name column.
    """
    organisms = Counter()
    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for i, row in enumerate(reader):
            if i >= sample_size:
                break
            sci = row.get("scientific_name", "").lower()
            if "escherichia" in sci or "shigella" in sci:
                organisms["ecoli_shigella"] += 1
            elif "klebsiella" in sci:
                organisms["klebsiella"] += 1
            else:
                organisms["other"] += 1

    if not organisms:
        return "unknown"

    return organisms.most_common(1)[0][0]


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def process_file(filepath: Path, dataset_label: str, chunksize: int = 100_000) -> dict:
    """
    Process a single metadata file:
    1. Read in chunks (for memory efficiency)
    2. Classify each record by geographic location
    3. Collect audit statistics
    4. Return results dict with dataframes and stats

    Parameters
    ----------
    filepath : Path
        Path to the input TSV file.
    dataset_label : str
        Either 'ecoli_shigella' or 'klebsiella'.
    chunksize : int
        Number of rows per chunk for chunked reading.

    Returns
    -------
    dict with keys: 'africa_df', 'uncertain_df', 'stats', 'completeness',
                    'country_counts', 'duplicates_info'
    """
    print(f"\n{'='*70}")
    print(f"Processing: {filepath.name}")
    print(f"Dataset:    {dataset_label}")
    print(f"File size:  {filepath.stat().st_size / 1e6:.1f} MB")
    print(f"{'='*70}")

    file_size = filepath.stat().st_size

    # --- Phase 1: Read and classify ---
    africa_chunks = []
    uncertain_chunks = []
    non_africa_count = 0
    total_rows = 0
    country_counter = Counter()
    classification_counter = Counter()

    # Track completeness
    field_total = Counter()
    field_present = Counter()

    # Track collection dates
    date_min = None
    date_max = None

    # Track potential duplicates by biosample_acc
    biosample_seen = Counter()

    chunk_num = 0
    reader = pd.read_csv(
        filepath,
        sep="\t",
        encoding="utf-8",
        encoding_errors="replace",
        dtype=str,          # Read everything as string to preserve data
        na_values=[],       # Don't auto-convert; we handle NULLs ourselves
        keep_default_na=False,
        chunksize=chunksize,
        low_memory=False,
        comment=None,
    )

    for chunk in reader:
        chunk_num += 1
        n = len(chunk)
        total_rows += n

        if chunk_num % 2 == 1:
            print(f"  Processing chunk {chunk_num} (rows {total_rows - n + 1}-{total_rows})...")

        # Verify expected columns exist
        if chunk_num == 1:
            actual_cols = set(chunk.columns)
            geo_col = COLUMN_MAP["geo_loc_name"]
            if geo_col not in actual_cols:
                raise KeyError(
                    f"Expected geographic column '{geo_col}' not found. "
                    f"Available columns: {sorted(actual_cols)}"
                )
            print(f"  Columns verified: {len(actual_cols)} columns found")
            print(f"  Geographic column: '{geo_col}'")

        # --- Classify each row ---
        country_parts = []
        standardized = []
        classifications = []

        geo_col = COLUMN_MAP["geo_loc_name"]
        for val in chunk[geo_col]:
            cp, std, cls_ = extract_country_from_geo(str(val))
            country_parts.append(cp)
            standardized.append(std)
            classifications.append(cls_)
            classification_counter[cls_] += 1
            if std:
                country_counter[std] += 1
            elif cls_ == "Non-Africa" and cp:
                country_counter[cp] += 1

        chunk = chunk.copy()
        chunk["country_extracted"] = country_parts
        chunk["country_standardized"] = standardized
        chunk["location_classification"] = classifications

        # --- Track completeness ---
        for field in AUDIT_FIELDS:
            if field in chunk.columns:
                field_total[field] += n
                non_null = chunk[field].apply(lambda x: not is_null(x)).sum()
                field_present[field] += non_null

        # --- Track collection dates ---
        if "collection_date" in chunk.columns:
            dates = chunk["collection_date"].apply(
                lambda x: x if not is_null(x) else None
            ).dropna()
            for d in dates:
                ds = str(d).strip()
                # NCBI dates can be YYYY, YYYY-MM, YYYY-MM-DD
                if len(ds) >= 4 and ds[:4].isdigit():
                    year_str = ds[:4]
                    if date_min is None or ds < date_min:
                        date_min = ds
                    if date_max is None or ds > date_max:
                        date_max = ds

        # --- Track potential duplicates ---
        if "biosample_acc" in chunk.columns:
            for val in chunk["biosample_acc"]:
                if not is_null(val):
                    biosample_seen[str(val).strip()] += 1

        # --- Separate Africa / Uncertain ---
        africa_mask = chunk["location_classification"] == "Africa"
        uncertain_mask = chunk["location_classification"] == "Uncertain"

        if africa_mask.any():
            africa_chunks.append(chunk[africa_mask])
        if uncertain_mask.any():
            uncertain_chunks.append(chunk[uncertain_mask])

        non_africa_count += (chunk["location_classification"] == "Non-Africa").sum()

    # --- Assemble results ---
    africa_df = pd.concat(africa_chunks, ignore_index=True) if africa_chunks else pd.DataFrame()
    uncertain_df = pd.concat(uncertain_chunks, ignore_index=True) if uncertain_chunks else pd.DataFrame()

    # --- Duplicate analysis ---
    potential_dups = {acc: count for acc, count in biosample_seen.items() if count > 1}

    # Completeness percentages
    completeness = {}
    for field in AUDIT_FIELDS:
        if field in chunk.columns:
            total = field_total.get(field, 0)
            present = field_present.get(field, 0)
            pct = (present / total * 100) if total > 0 else 0.0
            completeness[field] = {
                "total_records": total,
                "non_null_records": present,
                "completeness_pct": round(pct, 2),
            }
        else:
            completeness[field] = {
                "total_records": total_rows,
                "non_null_records": 0,
                "completeness_pct": 0.0,
                "note": "Column not found in dataset",
            }

    stats = {
        "filename": filepath.name,
        "filepath": str(filepath),
        "file_size_bytes": file_size,
        "file_size_mb": round(file_size / 1e6, 1),
        "dataset_label": dataset_label,
        "total_rows": total_rows,
        "africa_rows": len(africa_df),
        "non_africa_rows": non_africa_count,
        "uncertain_rows": len(uncertain_df),
        "date_min": date_min,
        "date_max": date_max,
        "n_potential_duplicate_biosamples": len(potential_dups),
        "n_duplicate_entries_total": sum(potential_dups.values()) - len(potential_dups)
            if potential_dups else 0,
        "classification_counts": dict(classification_counter),
        "processing_date": datetime.now().isoformat(),
    }

    print(f"\n  Results for {dataset_label}:")
    print(f"    Total rows:      {total_rows:,}")
    print(f"    Africa:          {len(africa_df):,}")
    print(f"    Non-Africa:      {non_africa_count:,}")
    print(f"    Uncertain:       {len(uncertain_df):,}")
    print(f"    Date range:      {date_min} to {date_max}")
    print(f"    Potential dups:  {len(potential_dups):,} biosamples appear >1 time")

    # African country breakdown
    african_countries_found = {k: v for k, v in country_counter.items()
                               if k in AFRICAN_COUNTRIES or k in AFRICAN_COUNTRY_ALIASES.values()}
    if african_countries_found:
        print(f"\n  African countries found:")
        for c, n in sorted(african_countries_found.items(), key=lambda x: -x[1]):
            print(f"    {c}: {n:,}")

    return {
        "africa_df": africa_df,
        "uncertain_df": uncertain_df,
        "stats": stats,
        "completeness": completeness,
        "country_counts": dict(country_counter),
        "potential_duplicates": potential_dups,
    }


def save_outputs(results: dict, dataset_label: str, processed_dir: Path):
    """Save filtered dataframes and audit files for one dataset."""

    # --- Africa records ---
    africa_file = processed_dir / f"{dataset_label}_africa_metadata.tsv"
    if len(results["africa_df"]) > 0:
        results["africa_df"].to_csv(africa_file, sep="\t", index=False)
        print(f"  Saved: {africa_file.name} ({len(results['africa_df']):,} rows)")
    else:
        # Save empty file with header
        results["africa_df"].to_csv(africa_file, sep="\t", index=False)
        print(f"  Saved: {africa_file.name} (0 rows -- no African records found)")

    # --- Uncertain records ---
    uncertain_file = processed_dir / f"{dataset_label}_uncertain_locations.tsv"
    if len(results["uncertain_df"]) > 0:
        results["uncertain_df"].to_csv(uncertain_file, sep="\t", index=False)
        print(f"  Saved: {uncertain_file.name} ({len(results['uncertain_df']):,} rows)")
    else:
        results["uncertain_df"].to_csv(uncertain_file, sep="\t", index=False)
        print(f"  Saved: {uncertain_file.name} (0 rows)")


def save_combined_audit(all_results: list, processed_dir: Path, results_dir: Path):
    """Save combined audit files across all datasets."""

    # --- metadata_audit_summary.csv ---
    audit_rows = []
    for r in all_results:
        s = r["stats"]
        audit_rows.append({
            "dataset": s["dataset_label"],
            "filename": s["filename"],
            "file_size_mb": s["file_size_mb"],
            "total_rows": s["total_rows"],
            "africa_rows": s["africa_rows"],
            "non_africa_rows": s["non_africa_rows"],
            "uncertain_rows": s["uncertain_rows"],
            "date_min": s["date_min"],
            "date_max": s["date_max"],
            "potential_duplicate_biosamples": s["n_potential_duplicate_biosamples"],
            "processing_date": s["processing_date"],
        })
    audit_df = pd.DataFrame(audit_rows)
    audit_file = processed_dir / "metadata_audit_summary.csv"
    audit_df.to_csv(audit_file, index=False)
    print(f"  Saved: {audit_file.name}")

    # --- country_record_counts.csv ---
    country_rows = []
    for r in all_results:
        for country, count in sorted(r["country_counts"].items(), key=lambda x: -x[1]):
            is_african = (country in AFRICAN_COUNTRIES or
                          country.lower() in _AFRICAN_LOOKUP)
            std_name = _AFRICAN_LOOKUP.get(country.lower(), "")
            country_rows.append({
                "dataset": r["stats"]["dataset_label"],
                "country": country,
                "standardized_country": std_name if is_african else "",
                "is_african": is_african,
                "record_count": count,
            })
    country_df = pd.DataFrame(country_rows)
    country_file = processed_dir / "country_record_counts.csv"
    country_df.to_csv(country_file, index=False)
    print(f"  Saved: {country_file.name}")

    # --- metadata_completeness.csv ---
    comp_rows = []
    for r in all_results:
        for field, info in r["completeness"].items():
            row = {"dataset": r["stats"]["dataset_label"], "field": field}
            row.update(info)
            comp_rows.append(row)
    comp_df = pd.DataFrame(comp_rows)
    comp_file = processed_dir / "metadata_completeness.csv"
    comp_df.to_csv(comp_file, index=False)
    print(f"  Saved: {comp_file.name}")

    # --- potential_duplicates.csv ---
    dup_rows = []
    for r in all_results:
        for acc, count in sorted(r["potential_duplicates"].items(), key=lambda x: -x[1]):
            dup_rows.append({
                "dataset": r["stats"]["dataset_label"],
                "biosample_acc": acc,
                "occurrence_count": count,
            })
    dup_df = pd.DataFrame(dup_rows)
    dup_file = processed_dir / "potential_duplicates.csv"
    dup_df.to_csv(dup_file, index=False)
    print(f"  Saved: {dup_file.name} ({len(dup_df):,} entries)")

    return audit_df, country_df, comp_df, dup_df


def generate_audit_report(
    all_results: list,
    audit_df: pd.DataFrame,
    country_df: pd.DataFrame,
    comp_df: pd.DataFrame,
    dup_df: pd.DataFrame,
    results_dir: Path,
    processed_dir: Path,
):
    """Generate the markdown audit report."""
    report_path = results_dir / "metadata_audit_report.md"

    lines = []
    lines.append("# Africa AMR Genomic Surveillance -- Metadata Audit Report\n")
    lines.append(f"**Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
    lines.append(f"**Pipeline:** `scripts/01_africa_metadata_filter.py`\n")
    lines.append("")

    # --- Disclaimer ---
    lines.append("> **Important:** This report summarizes metadata from NCBI Pathogen Detection")
    lines.append("> public genome submissions. Record counts reflect deposited isolates, **not**")
    lines.append("> disease prevalence or true AMR burden. Convenience sampling, sequencing")
    lines.append("> capacity disparities, and submission biases heavily influence these numbers.")
    lines.append("> Do not interpret record counts as epidemiological estimates.\n")

    # --- 1. Input Files ---
    lines.append("## 1. Input Files\n")
    lines.append("| File | Size (MB) | Rows | Dataset |")
    lines.append("|------|-----------|------|---------|")
    for r in all_results:
        s = r["stats"]
        lines.append(f"| `{s['filename']}` | {s['file_size_mb']} | {s['total_rows']:,} | {s['dataset_label']} |")
    lines.append("")

    # --- 2. Geographic Filtering ---
    lines.append("## 2. Geographic Filtering Results\n")
    lines.append("**Method:** Records classified using the `geo_loc_name` column. Country extracted")
    lines.append("from the portion before the first colon (`:`) delimiter. Matched against a curated")
    lines.append("list of 54 African Union member states plus common name variants and aliases.\n")
    lines.append("| Dataset | Total | Africa | Non-Africa | Uncertain |")
    lines.append("|---------|-------|--------|------------|-----------|")
    for r in all_results:
        s = r["stats"]
        lines.append(
            f"| {s['dataset_label']} | {s['total_rows']:,} | "
            f"{s['africa_rows']:,} | {s['non_africa_rows']:,} | "
            f"{s['uncertain_rows']:,} |"
        )
    lines.append("")
    lines.append("**Uncertain records** have missing, null, or unparseable `geo_loc_name` values.")
    lines.append("They are saved separately for manual review and are not counted as African.\n")

    # --- 3. African Country Breakdown ---
    lines.append("## 3. African Country Record Counts\n")
    african_records = country_df[country_df["is_african"] == True].copy()
    if len(african_records) > 0:
        for ds in african_records["dataset"].unique():
            ds_data = african_records[african_records["dataset"] == ds].sort_values(
                "record_count", ascending=False
            )
            lines.append(f"### {ds}\n")
            lines.append("| Country | Records |")
            lines.append("|---------|---------|")
            for _, row in ds_data.iterrows():
                std = row["standardized_country"] if row["standardized_country"] else row["country"]
                lines.append(f"| {std} | {row['record_count']:,} |")
            lines.append("")
    else:
        lines.append("*No African records identified in any dataset.*\n")

    # --- 4. Collection Date Coverage ---
    lines.append("## 4. Collection Date Coverage\n")
    lines.append("| Dataset | Earliest Date | Latest Date |")
    lines.append("|---------|---------------|-------------|")
    for r in all_results:
        s = r["stats"]
        lines.append(f"| {s['dataset_label']} | {s['date_min'] or 'N/A'} | {s['date_max'] or 'N/A'} |")
    lines.append("")
    lines.append("*Dates reflect values in `collection_date`. Some records use year-only or")
    lines.append("year-month format. Missing dates are not imputed.*\n")

    # --- 5. Metadata Completeness ---
    lines.append("## 5. Metadata Completeness\n")
    lines.append("Percentage of records with non-null values for key fields:\n")
    for ds in comp_df["dataset"].unique():
        ds_data = comp_df[comp_df["dataset"] == ds]
        lines.append(f"### {ds}\n")
        lines.append("| Field | Completeness (%) | Non-null / Total |")
        lines.append("|-------|------------------|------------------|")
        for _, row in ds_data.iterrows():
            note = f" ! {row.get('note', '')}" if pd.notna(row.get("note")) and row.get("note") else ""
            lines.append(
                f"| `{row['field']}` | {row['completeness_pct']:.1f}% | "
                f"{int(row['non_null_records']):,} / {int(row['total_records']):,} |{note}"
            )
        lines.append("")

    # --- 6. AMR Data Availability ---
    lines.append("## 6. AMR Data Availability\n")
    lines.append("### Resistance Genotype Fields\n")
    for r in all_results:
        ds = r["stats"]["dataset_label"]
        comp = r["completeness"]
        amr_fields = ["AMR_genotypes", "AMR_genotypes_core", "number_amr_genes", "number_core_amr_genes"]
        lines.append(f"**{ds}:**\n")
        for f in amr_fields:
            if f in comp:
                pct = comp[f]["completeness_pct"]
                lines.append(f"- `{f}`: {pct:.1f}% complete")
        lines.append("")

    lines.append("### AST Phenotype Fields\n")
    for r in all_results:
        ds = r["stats"]["dataset_label"]
        comp = r["completeness"]
        ast_fields = ["AST_phenotypes", "number_drugs_tested", "number_drugs_resistant"]
        lines.append(f"**{ds}:**\n")
        for f in ast_fields:
            if f in comp:
                pct = comp[f]["completeness_pct"]
                lines.append(f"- `{f}`: {pct:.1f}% complete")
        lines.append("")

    lines.append("> **Note:** The presence of AMR genotype annotations does not confirm clinical")
    lines.append("> resistance. Similarly, missing genotype data does not imply susceptibility.")
    lines.append("> Phenotypic AST results, where available, provide independent confirmation.\n")

    # --- 7. Duplicate Analysis ---
    lines.append("## 7. Duplicate Analysis\n")
    lines.append("Duplicates identified by `biosample_acc` appearing more than once in the same dataset:\n")
    lines.append("| Dataset | Biosample Accessions with Duplicates | Total Extra Entries |")
    lines.append("|---------|--------------------------------------|---------------------|")
    for r in all_results:
        s = r["stats"]
        lines.append(
            f"| {s['dataset_label']} | {s['n_potential_duplicate_biosamples']:,} | "
            f"{s['n_duplicate_entries_total']:,} |"
        )
    lines.append("")
    lines.append("**Methodology limitation:** Deduplication uses only `biosample_acc`. Records")
    lines.append("with different assembly accessions for the same biosample may represent")
    lines.append("legitimate re-assemblies rather than true duplicates. These potential duplicates")
    lines.append("are flagged but not automatically removed.\n")

    # --- 8. Column Mapping ---
    lines.append("## 8. Column Mapping Used\n")
    lines.append("The following column names from the NCBI Pathogen Detection schema were used:\n")
    lines.append("| Purpose | Column Name |")
    lines.append("|---------|-------------|")
    key_cols = [
        ("Geographic location", "geo_loc_name"),
        ("Organism", "scientific_name"),
        ("Collection date", "collection_date"),
        ("Sample source", "isolation_source"),
        ("Source type", "source_type"),
        ("Host organism", "host"),
        ("Host disease", "host_disease"),
        ("Isolate identifiers", "isolate_identifiers"),
        ("Biosample accession", "biosample_acc"),
        ("AMR genotypes", "AMR_genotypes"),
        ("Core AMR genotypes", "AMR_genotypes_core"),
        ("AST phenotypes", "AST_phenotypes"),
        ("Strain", "strain"),
        ("Serovar", "serovar"),
        ("Coordinates", "lat_lon"),
    ]
    for purpose, col in key_cols:
        lines.append(f"| {purpose} | `{col}` |")
    lines.append("")

    # --- 9. Warnings and Limitations ---
    lines.append("## 9. Warnings and Limitations\n")
    lines.append("1. **Sampling bias:** African countries with stronger genomic surveillance")
    lines.append("   programs (e.g., South Africa, Kenya, Nigeria) are likely over-represented")
    lines.append("   relative to countries with limited sequencing infrastructure.\n")
    lines.append("2. **Geographic resolution:** The `geo_loc_name` field provides variable")
    lines.append("   geographic granularity. Some records specify only the country; others")
    lines.append("   include region or city. Sub-national analysis requires additional parsing.\n")
    lines.append("3. **Temporal gaps:** Collection dates span a wide range but may cluster")
    lines.append("   around specific outbreaks or surveillance programs. Year-only dates")
    lines.append("   limit temporal resolution.\n")
    lines.append("4. **Missing metadata:** Substantial proportions of records lack host,")
    lines.append("   isolation source, or AST data. This limits clinical epidemiological")
    lines.append("   analysis. Missing data was preserved as-is; no imputation was performed.\n")
    lines.append("5. **Uncertain locations:** Records with missing or unparseable `geo_loc_name`")
    lines.append("   are classified as 'Uncertain' and saved separately. They may include")
    lines.append("   additional African isolates that could not be identified geographically.\n")
    lines.append("6. **No prevalence inference:** Record counts in this dataset reflect")
    lines.append("   sequencing submissions, not population-level AMR prevalence.\n")

    # --- 10. Output Files ---
    lines.append("## 10. Output Files\n")
    lines.append(f"All output files saved to: `{processed_dir}`\n")
    output_files = [
        "ecoli_shigella_africa_metadata.tsv",
        "klebsiella_africa_metadata.tsv",
        "ecoli_shigella_uncertain_locations.tsv",
        "klebsiella_uncertain_locations.tsv",
        "metadata_audit_summary.csv",
        "country_record_counts.csv",
        "metadata_completeness.csv",
        "potential_duplicates.csv",
    ]
    lines.append("| File | Description |")
    lines.append("|------|-------------|")
    descs = [
        "E. coli / Shigella records from African locations",
        "Klebsiella records from African locations",
        "E. coli / Shigella records with uncertain geography",
        "Klebsiella records with uncertain geography",
        "Summary statistics for each dataset",
        "Per-country record counts across datasets",
        "Field-level completeness percentages",
        "Biosample accessions appearing multiple times",
    ]
    for f, d in zip(output_files, descs):
        exists = (processed_dir / f).exists()
        status = "[OK]" if exists else "[MISSING]"
        lines.append(f"| `{f}` | {d} {status} |")
    lines.append("")
    lines.append(f"Audit report: `{report_path}`\n")

    # Write report
    report_text = "\n".join(lines)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(report_text)

    print(f"  Saved: {report_path}")
    return report_path


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def main():
    print("=" * 70)
    print("Africa AMR Genomic Surveillance -- Metadata Filtering Pipeline")
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Project root: {PROJECT_ROOT}")
    print("=" * 70)

    # --- Validate directories ---
    if not RAW_DIR.exists():
        print(f"ERROR: Raw data directory not found: {RAW_DIR}")
        sys.exit(1)

    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Output directory: {PROCESSED_DIR}")
    print(f"Results directory: {RESULTS_DIR}")

    # --- Discover files ---
    print("\n--- File Discovery ---")
    files = discover_metadata_files(RAW_DIR)
    print(f"Found {len(files)} metadata file(s):")
    for f in files:
        print(f"  {f.name} ({f.stat().st_size / 1e6:.1f} MB)")

    # --- Classify datasets ---
    print("\n--- Dataset Classification ---")
    file_labels = {}
    for f in files:
        label = classify_dataset(f)
        file_labels[f] = label
        print(f"  {f.name} -> {label}")

    # Verify we have both expected datasets
    labels_found = set(file_labels.values())
    if "ecoli_shigella" not in labels_found:
        print("WARNING: No E. coli/Shigella dataset identified.")
    if "klebsiella" not in labels_found:
        print("WARNING: No Klebsiella dataset identified.")

    # --- Process each file ---
    all_results = []
    for filepath, label in file_labels.items():
        try:
            result = process_file(filepath, label)
            all_results.append(result)

            # Save per-dataset outputs
            print(f"\n  Saving {label} outputs...")
            save_outputs(result, label, PROCESSED_DIR)

        except Exception as e:
            print(f"\nERROR processing {filepath.name}: {e}")
            import traceback
            traceback.print_exc()
            continue

    if not all_results:
        print("\nERROR: No files were processed successfully.")
        sys.exit(1)

    # --- Save combined audit files ---
    print(f"\n--- Saving Combined Audit Files ---")
    audit_df, country_df, comp_df, dup_df = save_combined_audit(
        all_results, PROCESSED_DIR, RESULTS_DIR
    )

    # --- Generate audit report ---
    print(f"\n--- Generating Audit Report ---")
    report_path = generate_audit_report(
        all_results, audit_df, country_df, comp_df, dup_df,
        RESULTS_DIR, PROCESSED_DIR
    )

    # --- Verify outputs ---
    print(f"\n--- Output Verification ---")
    expected_files = [
        PROCESSED_DIR / "ecoli_shigella_africa_metadata.tsv",
        PROCESSED_DIR / "klebsiella_africa_metadata.tsv",
        PROCESSED_DIR / "ecoli_shigella_uncertain_locations.tsv",
        PROCESSED_DIR / "klebsiella_uncertain_locations.tsv",
        PROCESSED_DIR / "metadata_audit_summary.csv",
        PROCESSED_DIR / "country_record_counts.csv",
        PROCESSED_DIR / "metadata_completeness.csv",
        PROCESSED_DIR / "potential_duplicates.csv",
        report_path,
    ]
    all_exist = True
    for ef in expected_files:
        exists = ef.exists()
        size = ef.stat().st_size if exists else 0
        status = "OK" if exists else "MISSING"
        print(f"  [{status}] {ef.name} ({size / 1024:.1f} KB)")
        if not exists:
            all_exist = False

    # --- Final Summary ---
    print(f"\n{'='*70}")
    print("PIPELINE SUMMARY")
    print(f"{'='*70}")
    for r in all_results:
        s = r["stats"]
        print(f"\n  {s['dataset_label']}:")
        print(f"    Input file:      {s['filename']}")
        print(f"    Total records:   {s['total_rows']:,}")
        print(f"    African records: {s['africa_rows']:,}")
        print(f"    Uncertain:       {s['uncertain_rows']:,}")
        print(f"    Non-African:     {s['non_africa_rows']:,}")

    print(f"\n  Output directory: {PROCESSED_DIR}")
    print(f"  Audit report:    {report_path}")

    if all_exist:
        print(f"\n  [OK] Pipeline completed successfully. All output files verified.")
    else:
        print(f"\n  !  Pipeline completed with warnings. Some output files missing.")

    print(f"\nFinished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_exist else 1


if __name__ == "__main__":
    sys.exit(main())
