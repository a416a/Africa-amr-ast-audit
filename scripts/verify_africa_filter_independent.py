#!/usr/bin/env python3
"""
verify_africa_filter_independent.py (v2)
==========================================
Independent verification of the raw NCBI Pathogen Detection inputs used by
the Africa AMR AST audit pipeline.

Written independently of the main pipeline (scripts/01-18). Checks three
filter-free anchors plus the Africa filter, straight from the raw metadata
TSV (PDG000000004.6359, E. coli/Shigella, published 2026-10-13T02:14Z):

  1. Total rows                                   == 588,600  (MC002)
  2. Rows with populated AST_phenotypes          == 11,052   (MC015)
     (in the raw TSV a missing AST entry is the literal string 'NULL')
  3. Africa filter (47 country labels, see below):
       records == 23,090, distinct labels == 47, AST == 79
     (MC004/MC011). The label is the geo_loc_name before the first ':',
     so 'Kenya: Nairobi' counts as Kenya. 'Swaziland' (15 records, 0 AST)
     is included as Eswatini; without it the total is 23,075.
     NOT counted: 'France: Reunion island' (409 records, labelled France),
     'France: Reunion' (1), 'France and Algeria' (1).

Counts of records and of AST-populated records are identical before and
after the PRJNA1322038 S<->R call correction, so this check is valid on
either the original or the corrected snapshot.

Usage:
    python scripts/verify_africa_filter_independent.py \
        --tsv data/raw/PDG000000004.6359.metadata.tsv

Exit code 0 = all anchors match; 1 = mismatch (see output).
Download: raw TSVs are not shipped with this repo (GitHub 100 MB limit);
see data/README.md for the NCBI FTP download instructions.
"""

import argparse
import csv
import sys

EXPECTED_TOTAL_ROWS = 588_600
EXPECTED_AST_POPULATED = 11_052
EXPECTED_AFRICA_RECORDS = 23_090
EXPECTED_AFRICA_LABELS = 47
EXPECTED_AFRICA_AST = 79

# 47 African country/territory labels (AU member states + Reunion + Mayotte),
# as they appear as the base part of geo_loc_name in the PD snapshot.
AFRICA_LABELS = {
    "Algeria", "Angola", "Benin", "Botswana", "Burkina Faso", "Burundi",
    "Cameroon", "Central African Republic", "Cote d'Ivoire",
    "Democratic Republic of the Congo", "Djibouti", "Egypt", "Ethiopia",
    "Gabon", "Gambia", "Ghana", "Guinea", "Guinea-Bissau", "Kenya",
    "Liberia", "Libya", "Madagascar", "Malawi", "Mali", "Mauritius",
    "Mayotte", "Morocco", "Mozambique", "Namibia", "Niger", "Nigeria",
    "Republic of the Congo", "Reunion", "Rwanda", "Sao Tome and Principe",
    "Senegal", "Somalia", "South Africa", "South Sudan", "Sudan",
    "Swaziland", "Tanzania", "Togo", "Tunisia", "Uganda", "Zambia",
    "Zimbabwe",
}


def main() -> int:
    ap = argparse.ArgumentParser(description="Independently verify raw PD TSV anchors.")
    ap.add_argument("--tsv", required=True, help="Path to PDG000000004.6359.metadata.tsv")
    args = ap.parse_args()

    total = 0
    ast_populated = 0
    africa_records = 0
    africa_ast = 0
    africa_labels = set()
    with open(args.tsv, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "AST_phenotypes" not in (reader.fieldnames or []):
            print("ERROR: 'AST_phenotypes' column not found in TSV header.")
            return 1
        if "geo_loc_name" not in (reader.fieldnames or []):
            print("ERROR: 'geo_loc_name' column not found in TSV header.")
            return 1
        for row in reader:
            total += 1
            value = (row.get("AST_phenotypes") or "").strip()
            is_ast = bool(value and value != "NULL")
            if is_ast:
                ast_populated += 1
            base = (row.get("geo_loc_name") or "").split(":")[0].strip()
            if base in AFRICA_LABELS:
                africa_records += 1
                africa_labels.add(base)
                if is_ast:
                    africa_ast += 1

    checks = [
        ("total rows", total, EXPECTED_TOTAL_ROWS),
        ("AST-populated rows", ast_populated, EXPECTED_AST_POPULATED),
        ("Africa records", africa_records, EXPECTED_AFRICA_RECORDS),
        ("Africa labels", len(africa_labels), EXPECTED_AFRICA_LABELS),
        ("Africa AST records", africa_ast, EXPECTED_AFRICA_AST),
    ]
    all_ok = True
    for name, got, want in checks:
        ok = got == want
        all_ok &= ok
        print(f"{name:<20} {got:>8,}  expected {want:>8,}  {'PASS' if ok else 'FAIL'}")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
