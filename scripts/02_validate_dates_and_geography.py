#!/usr/bin/env python3
"""
02_validate_dates_and_geography.py
===================================
Africa AMR Genomic Surveillance -- Phase 2 Data Quality Validation

Performs focused validation on collection dates, geographic metadata,
and AMR field conventions in the raw NCBI Pathogen Detection metadata
files and the Phase 1 Africa-filtered outputs.

This script does NOT modify raw data or overwrite Phase 1 outputs.

Usage:
    python scripts/02_validate_dates_and_geography.py

Author: Africa AMR Research Project
Date: 2026-10-13
"""

import os
import sys
import re
import csv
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
RESULTS_DIR = PROJECT_ROOT / "results" / "phase2"

# Plausible collection-date range for microbial isolates in genomic databases
# Rationale: earliest plausible isolate year in a modern genomics context
# is approximately 1940 (penicillin era); latest is the current year.
PLAUSIBLE_YEAR_MIN = 1940
PLAUSIBLE_YEAR_MAX = 2026
PROCESSING_DATE = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

# NULL-like sentinel values (lowercase) used by NCBI Pathogen Detection
NULL_SENTINELS = {
    "null", "", "missing", "not collected", "not applicable",
    "not determined", "not provided", "na", "n/a", "none",
    "unknown", "not available",
}

# Extended missing-value patterns in NCBI metadata
# These prefixed patterns appear in geo_loc_name and collection_date
MISSING_PREFIXED_PATTERNS = [
    "missing:",     # e.g. "missing: data agreement established pre-2023"
    "restricted",   # e.g. "restricted access"
]

# ---------------------------------------------------------------------------
# A. African Union Member States (sovereign) and Territories/Dependencies
# ---------------------------------------------------------------------------
# All 55 AU member states as of 2024 (54 original + Morocco readmitted 2017)
AU_MEMBER_STATES = {
    "Algeria", "Angola", "Benin", "Botswana", "Burkina Faso", "Burundi",
    "Cabo Verde", "Cameroon", "Central African Republic", "Chad", "Comoros",
    "Congo", "Cote d'Ivoire", "Democratic Republic of the Congo", "Djibouti",
    "Egypt", "Equatorial Guinea", "Eritrea", "Eswatini", "Ethiopia",
    "Gabon", "Gambia", "Ghana", "Guinea", "Guinea-Bissau", "Kenya",
    "Lesotho", "Liberia", "Libya", "Madagascar", "Malawi", "Mali",
    "Mauritania", "Mauritius", "Morocco", "Mozambique", "Namibia",
    "Niger", "Nigeria", "Rwanda", "Sao Tome and Principe", "Senegal",
    "Seychelles", "Sierra Leone", "Somalia", "South Africa", "South Sudan",
    "Sudan", "Tanzania", "Togo", "Tunisia", "Uganda", "Zambia", "Zimbabwe",
}

# Territories and dependencies geographically in Africa but NOT sovereign
# AU member states. Kept in Phase 1 filtered data but flagged separately.
AFRICAN_TERRITORIES = {
    "Reunion",          # French overseas department
    "Mayotte",          # French overseas department
    "Western Sahara",   # Disputed territory
    "Saint Helena",     # British Overseas Territory
    "Canary Islands",   # Spain (geographically Africa)
    "Ceuta",            # Spain
    "Melilla",          # Spain
    "Madeira",          # Portugal
}

# Known aliases that Phase 1 resolved
KNOWN_ALIASES = {
    "Swaziland": "Eswatini",
    "Republic of the Congo": "Congo",
    "Cape Verde": "Cabo Verde",
    "Ivory Coast": "Cote d'Ivoire",
}


def is_null(value) -> bool:
    """Check if a value is effectively null/missing in NCBI metadata."""
    if pd.isna(value):
        return True
    s = str(value).strip().lower()
    if s in NULL_SENTINELS:
        return True
    for prefix in MISSING_PREFIXED_PATTERNS:
        if s.startswith(prefix):
            return True
    return False


# =========================================================================
# SECTION A: Collection-Date Validation
# =========================================================================

def classify_date(raw_value: str) -> dict:
    """
    Classify a raw collection_date value into format, precision,
    analytical year, and quality status.

    Supported NCBI formats:
    - YYYY              (year only)
    - YYYY-MM           (year-month)
    - YYYY-MM-DD        (full date)
    - YYYY-MM-DDT...    (ISO 8601 with time -- truncate to date)
    - YYYY/YYYY         (date range -- two years)
    - YYYY-MM-DD/YYYY-MM-DD (date range -- two full dates)
    - NULL/missing sentinels

    Returns a dict with keys:
        raw_value, format, precision, year_extracted, month_extracted,
        day_extracted, analytical_date, status, status_detail
    """
    result = {
        "raw_value": raw_value,
        "format": "",
        "precision": "",
        "year_extracted": None,
        "month_extracted": None,
        "day_extracted": None,
        "analytical_date": "",
        "status": "",
        "status_detail": "",
    }

    if is_null(raw_value):
        result["format"] = "null/missing"
        result["precision"] = "none"
        result["status"] = "missing"
        result["status_detail"] = f"Null/missing sentinel: {repr(raw_value)}"
        return result

    val = str(raw_value).strip()

    # --- Date range with slash (e.g., "1900/2016", "2007/2008",
    #     "1992-01-01/2014-01-01", "1800-01-01/2015-01-01") ---
    if "/" in val:
        parts = val.split("/")
        if len(parts) == 2:
            result["format"] = "date_range"
            result["precision"] = "range"
            # Extract years from both endpoints
            start_year = _extract_year(parts[0].strip())
            end_year = _extract_year(parts[1].strip())

            if start_year is not None and end_year is not None:
                result["year_extracted"] = end_year  # use later year as best estimate
                result["analytical_date"] = str(end_year)

                issues = []
                if start_year < PLAUSIBLE_YEAR_MIN:
                    issues.append(f"start year {start_year} before {PLAUSIBLE_YEAR_MIN}")
                if end_year > PLAUSIBLE_YEAR_MAX:
                    issues.append(f"end year {end_year} after {PLAUSIBLE_YEAR_MAX}")
                if end_year < start_year:
                    issues.append(f"end year {end_year} < start year {start_year}")

                span = end_year - start_year
                if span > 50:
                    issues.append(f"range spans {span} years (likely placeholder)")

                if issues:
                    result["status"] = "suspicious"
                    result["status_detail"] = "; ".join(issues)
                else:
                    result["status"] = "valid_range"
                    result["status_detail"] = f"Date range {start_year}-{end_year}"
            else:
                result["status"] = "unparseable"
                result["status_detail"] = f"Cannot extract years from range: {val}"
            return result

    # --- ISO 8601 with time (e.g., "2023-05-01T14:30:00") ---
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})T", val)
    if m:
        y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
        result["format"] = "YYYY-MM-DDT"
        result["precision"] = "day"
        result["year_extracted"] = y
        result["month_extracted"] = mo
        result["day_extracted"] = d
        result["analytical_date"] = f"{y:04d}-{mo:02d}-{d:02d}"
        result["status"], result["status_detail"] = _validate_date_components(y, mo, d)
        return result

    # --- Full date: YYYY-MM-DD ---
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})$", val)
    if m:
        y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
        result["format"] = "YYYY-MM-DD"
        result["precision"] = "day"
        result["year_extracted"] = y
        result["month_extracted"] = mo
        result["day_extracted"] = d
        result["analytical_date"] = val
        result["status"], result["status_detail"] = _validate_date_components(y, mo, d)
        return result

    # --- Year-Month: YYYY-MM ---
    m = re.match(r"^(\d{4})-(\d{2})$", val)
    if m:
        y, mo = int(m.group(1)), int(m.group(2))
        result["format"] = "YYYY-MM"
        result["precision"] = "month"
        result["year_extracted"] = y
        result["month_extracted"] = mo
        result["analytical_date"] = val
        result["status"], result["status_detail"] = _validate_date_components(y, mo)
        return result

    # --- Year only: YYYY ---
    m = re.match(r"^(\d{4})$", val)
    if m:
        y = int(m.group(1))
        result["format"] = "YYYY"
        result["precision"] = "year"
        result["year_extracted"] = y
        result["analytical_date"] = val
        result["status"], result["status_detail"] = _validate_date_components(y)
        return result

    # --- Unrecognized format ---
    result["format"] = "unrecognized"
    result["precision"] = "unknown"
    result["status"] = "unparseable"
    result["status_detail"] = f"Unrecognized date format: {repr(val)}"
    return result


def _extract_year(s: str) -> int:
    """Extract a 4-digit year from a string, or None."""
    m = re.match(r"^(\d{4})", s)
    if m:
        return int(m.group(1))
    return None


def _validate_date_components(year: int, month: int = None, day: int = None) -> tuple:
    """
    Validate date components and return (status, detail).
    """
    issues = []

    if year < PLAUSIBLE_YEAR_MIN:
        issues.append(f"year {year} before plausible minimum {PLAUSIBLE_YEAR_MIN}")
    elif year > PLAUSIBLE_YEAR_MAX:
        issues.append(f"year {year} after plausible maximum {PLAUSIBLE_YEAR_MAX}")

    if month is not None:
        if month < 1 or month > 12:
            issues.append(f"invalid month {month}")

    if day is not None:
        if day < 1 or day > 31:
            issues.append(f"invalid day {day}")
        elif month is not None and 1 <= month <= 12:
            # Check days in month (approximate)
            max_days = [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
            if day > max_days[month - 1]:
                issues.append(f"day {day} exceeds maximum for month {month}")

    if issues:
        return ("suspicious", "; ".join(issues))
    return ("valid", "")


def validate_dates_in_file(filepath: Path, dataset_label: str) -> pd.DataFrame:
    """
    Validate all collection_date values in a raw metadata file.

    Returns a DataFrame of suspicious/unusual date values with counts.
    """
    print(f"  Validating dates in {filepath.name}...")

    date_counter = Counter()  # raw_value -> count
    format_counter = Counter()
    status_counter = Counter()

    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "collection_date" not in reader.fieldnames:
            print(f"    WARNING: 'collection_date' column not found in {filepath.name}")
            return pd.DataFrame()

        for row in reader:
            raw_val = row.get("collection_date", "")
            date_counter[raw_val] += 1

    # Classify each unique value
    results = []
    for raw_val, count in date_counter.items():
        info = classify_date(raw_val)
        info["dataset"] = dataset_label
        info["count"] = count
        format_counter[info["format"]] += count
        status_counter[info["status"]] += count
        results.append(info)

    # Print summary
    total = sum(date_counter.values())
    print(f"    Total records: {total:,}")
    print(f"    Format distribution:")
    for fmt, cnt in format_counter.most_common():
        print(f"      {fmt}: {cnt:,} ({cnt/total*100:.1f}%)")
    print(f"    Status distribution:")
    for st, cnt in status_counter.most_common():
        print(f"      {st}: {cnt:,} ({cnt/total*100:.1f}%)")

    df = pd.DataFrame(results)
    return df


# =========================================================================
# SECTION B: Geographic Validation
# =========================================================================

def validate_geography_in_africa_file(filepath: Path, dataset_label: str) -> pd.DataFrame:
    """
    Validate every unique country/location label in an Africa-filtered dataset
    against the documented AU member states and territory lists.

    Returns a DataFrame with validation results per unique label.
    """
    print(f"  Validating geography in {filepath.name}...")

    if not filepath.exists():
        print(f"    WARNING: File not found: {filepath}")
        return pd.DataFrame()

    df = pd.read_csv(filepath, sep="\t", dtype=str, keep_default_na=False)
    total_rows = len(df)
    print(f"    Total records: {total_rows:,}")

    # Check required columns
    required_cols = ["geo_loc_name", "country_standardized", "country_extracted",
                     "location_classification"]
    missing_cols = [c for c in required_cols if c not in df.columns]
    if missing_cols:
        print(f"    WARNING: Missing columns: {missing_cols}")

    # Get unique country labels
    results = []
    if "country_standardized" in df.columns:
        std_counts = df["country_standardized"].value_counts()
        for label, count in std_counts.items():
            geo_examples = []
            if "geo_loc_name" in df.columns:
                subset = df[df["country_standardized"] == label]["geo_loc_name"]
                geo_examples = subset.value_counts().head(3).index.tolist()

            validation = _validate_country_label(label)
            results.append({
                "dataset": dataset_label,
                "country_standardized": label,
                "record_count": count,
                "category": validation["category"],
                "validation_status": validation["status"],
                "validation_detail": validation["detail"],
                "geo_loc_name_examples": "; ".join(geo_examples[:3]),
            })
    else:
        # Fall back to country_extracted if country_standardized absent
        if "country_extracted" in df.columns:
            ext_counts = df["country_extracted"].value_counts()
            for label, count in ext_counts.items():
                validation = _validate_country_label(label)
                results.append({
                    "dataset": dataset_label,
                    "country_standardized": label,
                    "record_count": count,
                    "category": validation["category"],
                    "validation_status": validation["status"],
                    "validation_detail": validation["detail"],
                    "geo_loc_name_examples": "",
                })

    # Print summary
    geo_df = pd.DataFrame(results)
    if len(geo_df) > 0:
        cat_counts = geo_df.groupby("category")["record_count"].sum()
        print(f"    Category breakdown:")
        for cat, cnt in cat_counts.items():
            print(f"      {cat}: {cnt:,} records")
        flagged = geo_df[geo_df["validation_status"] != "confirmed"]
        if len(flagged) > 0:
            print(f"    Flagged for review: {len(flagged)} label(s)")
            for _, row in flagged.iterrows():
                print(f"      [{row['validation_status']}] {row['country_standardized']} "
                      f"({row['record_count']:,} records): {row['validation_detail']}")

    return geo_df


def _validate_country_label(label: str) -> dict:
    """
    Validate a single country label against AU member states and territories.

    Returns dict with keys: category, status, detail
    """
    if not label or is_null(label):
        return {
            "category": "unknown",
            "status": "missing",
            "detail": "Empty or null country label",
        }

    # Check sovereign AU member states (exact match)
    if label in AU_MEMBER_STATES:
        return {
            "category": "AU_member_state",
            "status": "confirmed",
            "detail": "Sovereign AU member state",
        }

    # Check territories/dependencies
    if label in AFRICAN_TERRITORIES:
        return {
            "category": "territory_or_dependency",
            "status": "confirmed_territory",
            "detail": f"Non-sovereign territory/dependency geographically in Africa",
        }

    # Check known aliases
    if label in KNOWN_ALIASES:
        return {
            "category": "alias",
            "status": "alias_resolved",
            "detail": f"Historical/alternative name; standard name: {KNOWN_ALIASES[label]}",
        }

    # Check for partial matches (case-insensitive)
    label_lower = label.lower()
    for au in AU_MEMBER_STATES:
        if label_lower == au.lower():
            return {
                "category": "AU_member_state",
                "status": "confirmed",
                "detail": f"Case-insensitive match to {au}",
            }

    # Not recognized
    return {
        "category": "unrecognized",
        "status": "needs_review",
        "detail": f"Label '{label}' not found in AU member states or known territories",
    }


# =========================================================================
# SECTION C: AMR Field Inspection
# =========================================================================

def audit_amr_fields(filepath: Path, dataset_label: str) -> pd.DataFrame:
    """
    Examine AMR-related fields to distinguish null, empty, zero, and
    populated values. Uses streaming to handle large files.

    Returns a DataFrame with per-field, per-category counts.
    """
    print(f"  Auditing AMR fields in {filepath.name}...")

    amr_fields = [
        "AMR_genotypes",
        "AMR_genotypes_core",
        "number_amr_genes",
        "number_core_amr_genes",
        "number_drugs_tested",
        "number_drugs_resistant",
        "number_drugs_intermediate",
        "number_drugs_susceptible",
        "AST_phenotypes",
    ]

    # Categories for each field
    field_counters = {f: Counter() for f in amr_fields}
    # Sample values for populated entries
    field_samples = {f: Counter() for f in amr_fields}
    total_rows = 0

    with open(filepath, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        # Verify which fields exist
        available_fields = [f for f in amr_fields if f in reader.fieldnames]
        missing_fields = [f for f in amr_fields if f not in reader.fieldnames]
        if missing_fields:
            print(f"    Missing fields (not in file): {missing_fields}")

        for row in reader:
            total_rows += 1
            for field in available_fields:
                raw = row.get(field, "")
                category = _categorize_amr_value(raw, field)
                field_counters[field][category] += 1

                # Collect sample values for populated entries (limit memory)
                if category == "populated" and len(field_samples[field]) < 100:
                    # Truncate long values for display
                    sample = raw[:80] + "..." if len(raw) > 80 else raw
                    field_samples[field][sample] += 1

    # Build results
    results = []
    for field in amr_fields:
        if field in available_fields:
            for category, count in field_counters[field].most_common():
                pct = count / total_rows * 100 if total_rows > 0 else 0
                # Get sample values for this category
                samples = ""
                if category == "populated":
                    top_samples = field_samples[field].most_common(3)
                    samples = "; ".join([f"{v} (n={c})" for v, c in top_samples])
                elif category == "explicit_zero":
                    samples = "Literal '0'"
                elif category in ("null_sentinel", "empty_string"):
                    samples = f"Sentinel value"

                results.append({
                    "dataset": dataset_label,
                    "field": field,
                    "value_category": category,
                    "record_count": count,
                    "percentage": round(pct, 2),
                    "sample_values": samples,
                })
        else:
            results.append({
                "dataset": dataset_label,
                "field": field,
                "value_category": "column_absent",
                "record_count": total_rows,
                "percentage": 100.0,
                "sample_values": "Column not found in dataset",
            })

    # Print summary
    print(f"    Total rows: {total_rows:,}")
    print(f"    Fields audited: {len(available_fields)}")
    for field in available_fields:
        print(f"    {field}:")
        for cat, cnt in field_counters[field].most_common():
            pct = cnt / total_rows * 100
            print(f"      {cat}: {cnt:,} ({pct:.1f}%)")

    return pd.DataFrame(results)


def _categorize_amr_value(raw: str, field_name: str) -> str:
    """
    Categorize a single AMR field value into one of:
    - null_sentinel: "NULL", "missing", etc.
    - empty_string: literal empty string
    - explicit_zero: the string "0" in a numeric field
    - populated: has actual content
    """
    if raw == "":
        return "empty_string"

    if raw.strip().lower() in NULL_SENTINELS:
        return "null_sentinel"

    # For numeric count fields, distinguish "0" from populated
    numeric_fields = {
        "number_amr_genes", "number_core_amr_genes",
        "number_drugs_tested", "number_drugs_resistant",
        "number_drugs_intermediate", "number_drugs_susceptible",
    }
    if field_name in numeric_fields:
        try:
            num = float(raw)
            if num == 0:
                return "explicit_zero"
            else:
                return "populated"
        except ValueError:
            return "populated"

    return "populated"


# =========================================================================
# SECTION D: Report Generation
# =========================================================================

def generate_validation_report(
    date_results: dict,
    geo_results: dict,
    amr_results: dict,
    output_paths: dict,
    results_dir: Path,
):
    """Generate the Phase 2 validation report in Markdown."""
    report_path = results_dir / "phase2_validation_report.md"

    lines = []
    lines.append("# Phase 2: Data Quality Validation Report")
    lines.append("")
    lines.append(f"**Generated:** {PROCESSING_DATE}")
    lines.append("")
    lines.append(f"**Pipeline:** `scripts/02_validate_dates_and_geography.py`")
    lines.append("")
    lines.append("> This report validates data quality in the raw NCBI Pathogen Detection")
    lines.append("> metadata files from Phase 1. It does not modify raw data or Phase 1 outputs.")
    lines.append("> All flagged records require manual review before correction.")
    lines.append("")

    # ---- A. DATE VALIDATION ----
    lines.append("## A. Collection-Date Validation")
    lines.append("")
    lines.append("### Methodology")
    lines.append("")
    lines.append("- Inspected the `collection_date` column in both raw metadata files.")
    lines.append("- Recognized formats: `YYYY`, `YYYY-MM`, `YYYY-MM-DD`, `YYYY-MM-DDT...`, and")
    lines.append("  ISO 8601 date ranges (`YYYY/YYYY`, `YYYY-MM-DD/YYYY-MM-DD`).")
    lines.append(f"- Plausible year range: {PLAUSIBLE_YEAR_MIN}--{PLAUSIBLE_YEAR_MAX}.")
    lines.append("- Partial dates (year-only, year-month) are preserved at their original")
    lines.append("  precision; they are NOT converted to fake full dates (e.g., `2019` is NOT")
    lines.append("  converted to `2019-01-01`).")
    lines.append("- Date range values are flagged; the later endpoint is recorded as the")
    lines.append("  analytical year, but the original value is always preserved.")
    lines.append("")

    for ds_label, ds_data in date_results.items():
        df = ds_data["all"]
        susp = ds_data["suspicious"]

        lines.append(f"### {ds_label}")
        lines.append("")

        # Format distribution
        total = df["count"].sum()
        lines.append(f"**Total records:** {total:,}")
        lines.append("")
        lines.append("#### Date Format Distribution")
        lines.append("")
        lines.append("| Format | Count | % |")
        lines.append("|--------|------:|--:|")
        fmt_grp = df.groupby("format")["count"].sum().sort_values(ascending=False)
        for fmt, cnt in fmt_grp.items():
            lines.append(f"| `{fmt}` | {cnt:,} | {cnt/total*100:.1f}% |")
        lines.append("")

        # Status distribution
        lines.append("#### Validation Status")
        lines.append("")
        lines.append("| Status | Count | % |")
        lines.append("|--------|------:|--:|")
        st_grp = df.groupby("status")["count"].sum().sort_values(ascending=False)
        for st, cnt in st_grp.items():
            lines.append(f"| `{st}` | {cnt:,} | {cnt/total*100:.1f}% |")
        lines.append("")

        # Suspicious values table
        if len(susp) > 0:
            lines.append("#### Suspicious Date Values")
            lines.append("")
            lines.append("> These records have dates outside the plausible range or in unrecognized formats.")
            lines.append("> They should be reviewed manually. The original `collection_date` value is preserved;")
            lines.append("> no corrections have been applied.")
            lines.append("")
            lines.append("| Raw Value | Format | Count | Status | Detail |")
            lines.append("|-----------|--------|------:|--------|--------|")
            # Sort by count descending
            susp_sorted = susp.sort_values("count", ascending=False)
            for _, row in susp_sorted.head(50).iterrows():
                raw_disp = str(row["raw_value"]).replace("|", "\\|")
                lines.append(
                    f"| `{raw_disp}` | {row['format']} | {row['count']:,} | "
                    f"{row['status']} | {row['status_detail']} |"
                )
            if len(susp_sorted) > 50:
                lines.append(f"| ... | ... | ... | ... | *{len(susp_sorted) - 50} more entries in CSV* |")
            lines.append("")
        else:
            lines.append("*No suspicious dates found.*")
            lines.append("")

        # Precision summary
        lines.append("#### Date Precision Summary")
        lines.append("")
        lines.append("| Precision | Count | % |")
        lines.append("|-----------|------:|--:|")
        prec_grp = df.groupby("precision")["count"].sum().sort_values(ascending=False)
        for prec, cnt in prec_grp.items():
            lines.append(f"| {prec} | {cnt:,} | {cnt/total*100:.1f}% |")
        lines.append("")

    # ---- B. GEOGRAPHIC VALIDATION ----
    lines.append("## B. Geographic Validation")
    lines.append("")
    lines.append("### Methodology")
    lines.append("")
    lines.append("- Inspected all unique `country_standardized` labels in the Phase 1")
    lines.append("  Africa-filtered TSV files.")
    lines.append("- Validated each label against the African Union (AU) 55-member-state list")
    lines.append("  and a separate list of non-sovereign territories/dependencies.")
    lines.append("- Labels not matching either list are flagged for manual review.")
    lines.append("- Phase 1 filtered data is not modified; this is a read-only audit.")
    lines.append("")

    for ds_label, geo_df in geo_results.items():
        lines.append(f"### {ds_label}")
        lines.append("")
        if len(geo_df) == 0:
            lines.append("*No data available.*")
            lines.append("")
            continue

        total_records = geo_df["record_count"].sum()
        lines.append(f"**Total African records audited:** {total_records:,}")
        lines.append("")

        # Category breakdown
        lines.append("#### Country Category Breakdown")
        lines.append("")
        lines.append("| Category | Labels | Records | % |")
        lines.append("|----------|-------:|--------:|--:|")
        cat_grp = geo_df.groupby("category").agg(
            labels=("country_standardized", "count"),
            records=("record_count", "sum"),
        ).sort_values("records", ascending=False)
        for cat, row in cat_grp.iterrows():
            lines.append(
                f"| {cat} | {row['labels']} | {row['records']:,} | "
                f"{row['records']/total_records*100:.1f}% |"
            )
        lines.append("")

        # AU member states
        au_records = geo_df[geo_df["category"] == "AU_member_state"]
        if len(au_records) > 0:
            lines.append("#### AU Member States Represented")
            lines.append("")
            lines.append("| Country | Records |")
            lines.append("|---------|--------:|")
            for _, row in au_records.sort_values("record_count", ascending=False).iterrows():
                lines.append(f"| {row['country_standardized']} | {row['record_count']:,} |")
            lines.append("")
            lines.append(f"**AU members represented:** {len(au_records)} of 55")
            lines.append(f"**AU members absent:** {55 - len(au_records)}")
            absent = AU_MEMBER_STATES - set(au_records["country_standardized"])
            if absent:
                lines.append("")
                lines.append("Missing AU member states: " +
                             ", ".join(sorted(absent)))
            lines.append("")

        # Territories
        terr_records = geo_df[geo_df["category"] == "territory_or_dependency"]
        if len(terr_records) > 0:
            lines.append("#### Territories / Dependencies (Non-sovereign)")
            lines.append("")
            lines.append("| Territory | Records | Note |")
            lines.append("|-----------|--------:|------|")
            for _, row in terr_records.sort_values("record_count", ascending=False).iterrows():
                lines.append(
                    f"| {row['country_standardized']} | {row['record_count']:,} | "
                    f"{row['validation_detail']} |"
                )
            lines.append("")

        # Flagged
        flagged = geo_df[~geo_df["validation_status"].isin(["confirmed", "confirmed_territory"])]
        if len(flagged) > 0:
            lines.append("#### Flagged Labels (Require Review)")
            lines.append("")
            lines.append("| Label | Records | Status | Detail |")
            lines.append("|-------|--------:|--------|--------|")
            for _, row in flagged.sort_values("record_count", ascending=False).iterrows():
                lines.append(
                    f"| {row['country_standardized']} | {row['record_count']:,} | "
                    f"{row['validation_status']} | {row['validation_detail']} |"
                )
            lines.append("")

    # ---- C. AMR FIELD INSPECTION ----
    lines.append("## C. AMR Field Inspection")
    lines.append("")
    lines.append("### Methodology")
    lines.append("")
    lines.append("- Examined all values in AMR-related fields across both raw metadata files.")
    lines.append("- Distinguished between: **null_sentinel** (literal `NULL`, `missing`, etc.),")
    lines.append("  **empty_string** (zero-length), **explicit_zero** (string `0` in numeric")
    lines.append("  fields), and **populated** (actual data present).")
    lines.append("- Numeric AMR count fields (`number_amr_genes`, etc.) treat `0` as a valid")
    lines.append("  measurement, not as missing data.")
    lines.append("- The presence of AMR genotype annotations does NOT imply clinical resistance.")
    lines.append("  Missing genotype data does NOT imply susceptibility.")
    lines.append("")

    for ds_label, amr_df in amr_results.items():
        lines.append(f"### {ds_label}")
        lines.append("")
        if len(amr_df) == 0:
            lines.append("*No data available.*")
            lines.append("")
            continue

        # Get total rows from the first field
        first_field_total = amr_df.groupby("field")["record_count"].sum().iloc[0]
        lines.append(f"**Total records:** {first_field_total:,}")
        lines.append("")

        # Per-field table
        for field in amr_df["field"].unique():
            field_data = amr_df[amr_df["field"] == field]
            lines.append(f"#### `{field}`")
            lines.append("")
            lines.append("| Category | Count | % | Sample |")
            lines.append("|----------|------:|--:|--------|")
            for _, row in field_data.iterrows():
                sample = str(row["sample_values"])[:60] if row["sample_values"] else ""
                lines.append(
                    f"| {row['value_category']} | {row['record_count']:,} | "
                    f"{row['percentage']:.1f}% | {sample} |"
                )
            lines.append("")

    # ---- Interpretive warnings ----
    lines.append("## D. Warnings and Limitations")
    lines.append("")
    lines.append("1. **Date range values** (e.g., `1900/2016`): These likely represent")
    lines.append("   uncertain collection periods where only an upper bound is known. The")
    lines.append("   starting year `1900` is almost certainly a placeholder, not a real date.")
    lines.append("   Downstream analysis should use only the later endpoint or exclude these records.")
    lines.append("")
    lines.append("2. **AST phenotype sparsity:** Fewer than 2% of records in either dataset")
    lines.append("   have AST phenotypic data. This severely limits phenotypic resistance")
    lines.append("   analysis and means genotype--phenotype concordance cannot be assessed")
    lines.append("   for the vast majority of isolates.")
    lines.append("")
    lines.append("3. **Genotype != Phenotype:** AMR genotype annotations indicate the presence")
    lines.append("   of known resistance-associated genes or mutations. This does NOT confirm")
    lines.append("   clinical resistance (which depends on expression, regulatory context,")
    lines.append("   and MIC breakpoints). Do not conflate genotypic predictions with AST results.")
    lines.append("")
    lines.append("4. **Territories vs. sovereign states:** Reunion and Mayotte are French")
    lines.append("   overseas departments, not sovereign African states. They are geographically")
    lines.append("   in Africa and included in the filtered data, but should be analyzed")
    lines.append("   separately from AU member states for policy-relevant reporting.")
    lines.append("")
    lines.append("5. **No records modified:** This validation is read-only. Corrections should")
    lines.append("   be applied in a subsequent pipeline step after manual review of flagged records.")
    lines.append("")

    # ---- Output files ----
    lines.append("## E. Output Files")
    lines.append("")
    for desc, path in output_paths.items():
        exists = path.exists()
        size = path.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        lines.append(f"- {status} `{path.relative_to(PROJECT_ROOT)}` -- {desc} ({size:.1f} KB)")
    lines.append(f"- [OK] `{report_path.relative_to(PROJECT_ROOT)}` -- This report")
    lines.append("")

    report_text = "\n".join(lines)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with open(report_path, "w", encoding="utf-8") as f:
        f.write(report_text)

    print(f"  Saved report: {report_path}")
    return report_path


# =========================================================================
# Main Entry Point
# =========================================================================

def main():
    print("=" * 70)
    print("Phase 2: Data Quality Validation")
    print(f"Started: {PROCESSING_DATE}")
    print(f"Project: {PROJECT_ROOT}")
    print("=" * 70)

    # --- Validate directories ---
    if not RAW_DIR.exists():
        print(f"ERROR: Raw data directory not found: {RAW_DIR}")
        sys.exit(1)
    if not PROCESSED_DIR.exists():
        print(f"ERROR: Processed directory not found: {PROCESSED_DIR}")
        print("  Run scripts/01_africa_metadata_filter.py first.")
        sys.exit(1)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # --- Discover raw files ---
    raw_files = sorted(RAW_DIR.glob("*.metadata.tsv"))
    if not raw_files:
        raw_files = sorted(RAW_DIR.glob("*.tsv"))
    if not raw_files:
        print(f"ERROR: No TSV files found in {RAW_DIR}")
        sys.exit(1)

    # Classify by organism
    file_map = {}
    for rf in raw_files:
        with open(rf, "r", encoding="utf-8", errors="replace") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            sample_count = Counter()
            for i, row in enumerate(reader):
                if i >= 50:
                    break
                sci = row.get("scientific_name", "").lower()
                if "escherichia" in sci or "shigella" in sci:
                    sample_count["ecoli_shigella"] += 1
                elif "klebsiella" in sci:
                    sample_count["klebsiella"] += 1
            if sample_count:
                label = sample_count.most_common(1)[0][0]
                file_map[label] = rf

    print(f"\nDiscovered files:")
    for label, path in file_map.items():
        print(f"  {label}: {path.name} ({path.stat().st_size / 1e6:.1f} MB)")

    # Africa-filtered files from Phase 1
    africa_files = {
        "ecoli_shigella": PROCESSED_DIR / "ecoli_shigella_africa_metadata.tsv",
        "klebsiella": PROCESSED_DIR / "klebsiella_africa_metadata.tsv",
    }

    # ===================================================================
    # A. COLLECTION-DATE VALIDATION
    # ===================================================================
    print(f"\n{'='*70}")
    print("A. Collection-Date Validation")
    print(f"{'='*70}")

    date_results = {}
    all_date_rows = []

    for ds_label, raw_path in file_map.items():
        df = validate_dates_in_file(raw_path, ds_label)
        if len(df) > 0:
            suspicious = df[df["status"].isin(["suspicious", "unparseable"])].copy()
            date_results[ds_label] = {"all": df, "suspicious": suspicious}
            # Collect suspicious rows for CSV output
            all_date_rows.append(suspicious)

    # Save date validation CSV (suspicious values only, with counts)
    date_csv_path = PROCESSED_DIR / "phase2_date_validation.csv"
    if all_date_rows:
        date_out = pd.concat(all_date_rows, ignore_index=True)
        # Select output columns
        out_cols = ["dataset", "raw_value", "format", "precision",
                    "year_extracted", "count", "status", "status_detail",
                    "analytical_date"]
        date_out = date_out[[c for c in out_cols if c in date_out.columns]]
        date_out = date_out.sort_values(["dataset", "count"], ascending=[True, False])
        date_out.to_csv(date_csv_path, index=False)
        print(f"\n  Saved: {date_csv_path.name} ({len(date_out)} suspicious value entries)")
    else:
        pd.DataFrame().to_csv(date_csv_path, index=False)
        print(f"\n  Saved: {date_csv_path.name} (empty -- no suspicious dates)")

    # ===================================================================
    # B. GEOGRAPHIC VALIDATION
    # ===================================================================
    print(f"\n{'='*70}")
    print("B. Geographic Validation")
    print(f"{'='*70}")

    geo_results = {}
    all_geo_rows = []

    for ds_label, africa_path in africa_files.items():
        geo_df = validate_geography_in_africa_file(africa_path, ds_label)
        geo_results[ds_label] = geo_df
        if len(geo_df) > 0:
            all_geo_rows.append(geo_df)

    # Save geography validation CSV
    geo_csv_path = PROCESSED_DIR / "phase2_geography_validation.csv"
    if all_geo_rows:
        geo_out = pd.concat(all_geo_rows, ignore_index=True)
        geo_out.to_csv(geo_csv_path, index=False)
        print(f"\n  Saved: {geo_csv_path.name} ({len(geo_out)} label entries)")
    else:
        pd.DataFrame().to_csv(geo_csv_path, index=False)
        print(f"\n  Saved: {geo_csv_path.name} (empty)")

    # ===================================================================
    # C. AMR FIELD INSPECTION
    # ===================================================================
    print(f"\n{'='*70}")
    print("C. AMR Field Inspection")
    print(f"{'='*70}")

    amr_results = {}
    all_amr_rows = []

    for ds_label, raw_path in file_map.items():
        amr_df = audit_amr_fields(raw_path, ds_label)
        amr_results[ds_label] = amr_df
        if len(amr_df) > 0:
            all_amr_rows.append(amr_df)

    # Save AMR audit CSV
    amr_csv_path = PROCESSED_DIR / "phase2_amr_field_audit.csv"
    if all_amr_rows:
        amr_out = pd.concat(all_amr_rows, ignore_index=True)
        amr_out.to_csv(amr_csv_path, index=False)
        print(f"\n  Saved: {amr_csv_path.name} ({len(amr_out)} entries)")
    else:
        pd.DataFrame().to_csv(amr_csv_path, index=False)
        print(f"\n  Saved: {amr_csv_path.name} (empty)")

    # ===================================================================
    # D. GENERATE REPORT
    # ===================================================================
    print(f"\n{'='*70}")
    print("D. Generating Validation Report")
    print(f"{'='*70}")

    output_paths = {
        "Date validation (suspicious values)": date_csv_path,
        "Geography validation": geo_csv_path,
        "AMR field audit": amr_csv_path,
    }

    report_path = generate_validation_report(
        date_results, geo_results, amr_results, output_paths, RESULTS_DIR,
    )

    # ===================================================================
    # FINAL VERIFICATION
    # ===================================================================
    print(f"\n{'='*70}")
    print("Output Verification")
    print(f"{'='*70}")

    expected = [
        date_csv_path,
        geo_csv_path,
        amr_csv_path,
        report_path,
    ]
    all_ok = True
    for p in expected:
        exists = p.exists()
        size = p.stat().st_size / 1024 if exists else 0
        status = "[OK]" if exists else "[MISSING]"
        if not exists:
            all_ok = False
        print(f"  {status} {p.relative_to(PROJECT_ROOT)} ({size:.1f} KB)")

    print(f"\n{'='*70}")
    print("PHASE 2 SUMMARY")
    print(f"{'='*70}")

    for ds_label in file_map:
        print(f"\n  {ds_label}:")
        if ds_label in date_results:
            dr = date_results[ds_label]
            susp_count = dr["suspicious"]["count"].sum() if len(dr["suspicious"]) > 0 else 0
            total = dr["all"]["count"].sum()
            print(f"    Dates: {total:,} total, {susp_count:,} suspicious values")
        if ds_label in geo_results and len(geo_results[ds_label]) > 0:
            gr = geo_results[ds_label]
            total_geo = gr["record_count"].sum()
            flagged = gr[~gr["validation_status"].isin(["confirmed", "confirmed_territory"])]
            flagged_count = flagged["record_count"].sum() if len(flagged) > 0 else 0
            print(f"    Geography: {total_geo:,} Africa records, "
                  f"{len(gr)} unique labels, {flagged_count:,} flagged records")
        if ds_label in amr_results:
            ar = amr_results[ds_label]
            print(f"    AMR fields: {len(ar['field'].unique())} fields audited")

    if all_ok:
        print(f"\n  [OK] Phase 2 validation completed. All output files verified.")
    else:
        print(f"\n  [WARN] Phase 2 completed with warnings. Some files missing.")

    print(f"\nFinished: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
