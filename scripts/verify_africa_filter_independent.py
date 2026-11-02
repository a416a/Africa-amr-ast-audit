#!/usr/bin/env python3
"""
verify_africa_filter_independent.py
====================================
Independent verification of the raw NCBI Pathogen Detection inputs used by
the Africa AMR AST audit pipeline.

This script was written independently of the main pipeline (scripts/01-18)
and checks two filter-free anchors straight from the raw metadata TSV:

  1. Total rows in the E. coli/Shigella snapshot  == 588,600
     (manuscript claim MC002; file PDG000000004.6359.metadata.tsv,
      published 2026-10-13T02:14Z)
  2. Rows with a populated AST_phenotypes field  == 11,052
     (manuscript claim MC015; in the raw TSV a missing AST entry is the
      literal string 'NULL', not an empty field)

Counts of records and of AST-populated records are identical before and
after the PRJNA1322038 S<->R call correction, so this check is valid on
either the original or the corrected snapshot.

Usage:
    python scripts/verify_africa_filter_independent.py \
        --tsv data/raw/PDG000000004.6359.metadata.tsv

Exit code 0 = both anchors match; 1 = mismatch (see output).
Download: raw TSVs are not shipped with this repo (GitHub 100 MB limit);
see data/README.md for the NCBI FTP download instructions.
"""

import argparse
import csv
import sys

EXPECTED_TOTAL_ROWS = 588_600
EXPECTED_AST_POPULATED = 11_052


def main() -> int:
    ap = argparse.ArgumentParser(description="Independently verify raw PD TSV anchors.")
    ap.add_argument("--tsv", required=True, help="Path to PDG000000004.6359.metadata.tsv")
    args = ap.parse_args()

    total = 0
    ast_populated = 0
    with open(args.tsv, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if "AST_phenotypes" not in (reader.fieldnames or []):
            print("ERROR: 'AST_phenotypes' column not found in TSV header.")
            return 1
        for row in reader:
            total += 1
            value = (row.get("AST_phenotypes") or "").strip()
            if value and value != "NULL":
                ast_populated += 1

    ok_total = total == EXPECTED_TOTAL_ROWS
    ok_ast = ast_populated == EXPECTED_AST_POPULATED
    print(f"total rows:        {total:>8,}  expected {EXPECTED_TOTAL_ROWS:>8,}  {'PASS' if ok_total else 'FAIL'}")
    print(f"AST-populated:     {ast_populated:>8,}  expected {EXPECTED_AST_POPULATED:>8,}  {'PASS' if ok_ast else 'FAIL'}")
    return 0 if (ok_total and ok_ast) else 1


if __name__ == "__main__":
    sys.exit(main())
