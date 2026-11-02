#!/usr/bin/env python3
"""
run_all.py: Master Reproducibility & Pipeline Orchestrator
==========================================================
Single entry point that executes the complete Africa AMR AST Audit pipeline from
raw NCBI Pathogen Detection TSVs (`data/raw/PDG000000004.6359.metadata.tsv` and
`data/raw/PDG000000012.2549.metadata.tsv`) and cached BioSample XMLs
(`data/processed/biosample_xml/*.xml`) to produce all processed datasets,
manuscript tables (Tables 1-3), figure data CSVs (Figures a-e), supplementary
tables (<= 24 August 2026), SHA-256 checksums, and the 75-metric numbers ledger.

Usage:
  python run_all.py                 # Full end-to-end execution of scripts 01..17
  python run_all.py --from-filtered # Skip raw TSV streaming (01..02) and run 03..17
  python run_all.py --verify-only   # Verify inputs, run core audit & table scripts (11..17), and verify checksums/ledger

Constraints:
  - Uses ONLY relative paths resolved from `Path(__file__).resolve().parent`.
  - Never modifies raw files in `data/raw/`.
"""

import argparse
import hashlib
import os
import subprocess
import sys
import time
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
SCRIPTS_DIR = BASE_DIR / "scripts"
RAW_DIR = BASE_DIR / "data" / "raw"
PROC_DIR = BASE_DIR / "data" / "processed"

EXPECTED_RAW_FILES = {
    "PDG000000004.6359.metadata.tsv": {
        "bytes": 550512470,
        "sha256": "21d54eedd59321ef3f950c7e5d279430ffd15aacbb1da2be9b6c89a07a86955a",
        "url": "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Escherichia_coli_Shigella/PDG000000004.6359/Metadata/PDG000000004.6359.metadata.tsv",
    },
    "PDG000000012.2549.metadata.tsv": {
        "bytes": 192454300,
        "sha256": "9bcbca231ce09fef76c96982ff4a8541dd6f45e367dc683533cecd0ad07dc30d",
        "url": "https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Klebsiella/PDG000000012.2549/Metadata/PDG000000012.2549.metadata.tsv",
    },
}

PIPELINE_SCRIPTS = [
    ("01_africa_metadata_filter.py", "Filter raw NCBI Pathogen Detection TSVs to African records"),
    ("02_validate_dates_and_geography.py", "Validate collection dates, geographical tags, and INSDC countries"),
    ("03_africa_detailed_analysis.py", "Generate initial species, country, and AMR gene summaries"),
    ("04_ast_deep_dive.py", "Deep-dive audit of AST phenotypes and BioProject distributions"),
    ("05_dedup_and_reanalysis.py", "Deduplicate records by BioSample and verify strain/sample overlap"),
    ("06_species_geography_ast_audit.py", "Audit species taxonomy and geographic coverage across 36 African countries"),
    ("07_species_snapshot_ast.py", "Compare snapshot cutoffs (<= 24 Aug 2026 vs full October 2026 release)"),
    ("08_main_and_supplementary_tables.py", "Build foundational main and supplementary country/species tables"),
    ("09_ast_genotype_phenotype.py", "Initial genotype-phenotype concordance analysis on raw TSV AST calls"),
    ("10_reconciliation_and_validation.py", "Reconcile cross-phase counts and validate dataset consistency"),
    ("11_phase7_rebuild_and_project_profiles.py", "Rebuild clean project profiles and literature linkage tables"),
    ("12_ast_audit_and_numbers_ledger.py", "Audit AST BioProjects and initialize the verified numbers ledger"),
    ("13_xml_audit_wilson_ci_and_ledger_tests.py", "Audit PRJNA1322038 BioSample XMLs, Wilson 95% CIs, and ledger assertions"),
    ("14_full_xml_audit_timeline_sensitivity_and_ledger.py", "Full 319-isolate BioSample XML vs TSV audit, release timelines, and MIC/I->R sensitivity"),
    ("15_brinkac_timeline_esbl_sensitivity.py", "Brinkac 2019 check, descriptor XML timestamps, and ESBL definition (a) vs (b) sensitivity"),
    ("16_manuscript_tables_figures_and_reproducibility.py", "Generate Manuscript Tables 1-3, manuscript_numbers_check, Figures a-e, ESBL list, <=24 Aug tables, and SHA-256 checksums"),
    ("17_catalog_esbl_carbapenemase_figures_and_manuscript_check.py", "AMRFinderPlus ReferenceGeneCatalog audit (ESBL & Carbapenemase), GP re-run, Figures 1-4 (PNG/SVG/captions), and expanded manuscript_numbers_check & ledger"),
    ("18_phase16_reconciliation_global_comparator_and_release.py", "Dynamic manuscript_numbers_check rebuild, MC038-MC043 & Carbapenemase retractions, Rest-of-World comparator, Figure numbers table, PNG metadata strip, docs/working_notes archive, and release/ folder"),
]


def verify_raw_files(require_raw: bool = True) -> bool:
    print("=" * 88)
    print("STEP 0: Checking Raw NCBI Pathogen Detection TSV Inputs (`data/raw/`)")
    print("=" * 88)
    all_ok = True
    for fname, meta in EXPECTED_RAW_FILES.items():
        fpath = RAW_DIR / fname
        if not fpath.exists():
            print(f"  [MISSING] data/raw/{fname}")
            print(f"            Download from: {meta['url']}")
            print(f"            See data/README.md for full download and verification instructions.")
            all_ok = False
        else:
            size = fpath.stat().st_size
            if size != meta["bytes"]:
                print(f"  [SIZE MISMATCH] data/raw/{fname}: got {size:,}, expected {meta['bytes']:,}")
                all_ok = False
                continue
            h = hashlib.sha256()
            with open(fpath, "rb") as f:
                for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
                    h.update(block)
            if h.hexdigest() == meta["sha256"]:
                print(f"  [OK] data/raw/{fname} ({size:,} bytes, SHA-256 matches)")
            else:
                print(f"  [SHA-256 MISMATCH] data/raw/{fname}: got {h.hexdigest()}")
                all_ok = False
    if not all_ok and require_raw:
        print("\nERROR: Required raw TSV files are missing or incomplete. See `data/README.md`.")
        return False
    return True


def verify_no_absolute_paths() -> bool:
    print("\n" + "=" * 88)
    print("STEP 1: Auditing `scripts/01_*.py` .. `16_*.py` and `run_all.py` for Hardcoded Paths")
    print("=" * 88)
    forbidden = ["C:" + "\\Users\\", "C:" + "/Users/", "/Users/" + "Azeem", "One" + "Drive\\Documents", "One" + "Drive/Documents"]
    files_to_check = sorted(SCRIPTS_DIR.glob("*.py")) + [BASE_DIR / "run_all.py"]
    violations = []
    for fpath in files_to_check:
        text = fpath.read_text(encoding="utf-8", errors="replace")
        for pat in forbidden:
            if pat.lower() in text.lower():
                violations.append((fpath.relative_to(BASE_DIR).as_posix(), pat))
    if violations:
        for rel, pat in violations:
            print(f"  [FAIL] {rel} contains forbidden path pattern: {pat}")
        return False
    print(f"  [PASS] Audited {len(files_to_check)} Python scripts: 0 hardcoded user/absolute paths found.")
    return True


def run_script(script_name: str, description: str, idx: int, total: int) -> float:
    script_path = SCRIPTS_DIR / script_name
    if not script_path.exists():
        raise FileNotFoundError(f"Missing script: {script_path.relative_to(BASE_DIR)}")
    print("\n" + "-" * 88)
    print(f"[{idx:02d}/{total:02d}] Running `scripts/{script_name}`")
    print(f"        Task: {description}")
    print("-" * 88)
    t0 = time.time()
    env = os.environ.copy()
    env["PYTHONIOENCODING"] = "utf-8"
    result = subprocess.run(
        [sys.executable, str(script_path)],
        cwd=str(BASE_DIR),
        env=env,
    )
    elapsed = time.time() - t0
    if result.returncode != 0:
        raise RuntimeError(f"Script `scripts/{script_name}` failed with exit code {result.returncode}")
    print(f"--> Completed `scripts/{script_name}` in {elapsed:.1f}s (exit code 0)")
    return elapsed


def verify_outputs() -> None:
    print("\n" + "=" * 88)
    print("FINAL VERIFICATION: Checking Generated Outputs, Manuscript Numbers & Ledger")
    print("=" * 88)
    required_outputs = [
        "data/processed/ecoli_shigella_africa_metadata.tsv",
        "data/processed/klebsiella_africa_metadata.tsv",
        "data/processed/final_ast_analysis_dataset_319_records.csv",
        "data/processed/final_ast_analysis_dataset_319_long.csv",
        "data/processed/prjna351846_93_records_geo_loc_name_breakdown.csv",
        "data/processed/prjna351846_all_93_records_detail.csv",
        "data/processed/manuscript_tables/table1_ast_availability.csv",
        "data/processed/manuscript_tables/table2_top5_countries.csv",
        "data/processed/manuscript_tables/table3_bioproject_literature_linkage.csv",
        "data/processed/manuscript_numbers_check.csv",
        "data/processed/figure_data/fig_a_country_total_vs_ast.csv",
        "data/processed/figure_data/fig_b_cumulative_ast_share_by_project.csv",
        "data/processed/figure_data/fig_c_project_2d_linkage_matrix.csv",
        "data/processed/figure_data/fig_c_project_2d_linkage_counts.csv",
        "data/processed/figure_data/fig_d_genotype_phenotype_before_after.csv",
        "data/processed/figure_data/fig_e_prjna1322038_inversion_before_after.csv",
        "data/processed/figure_data/fig_e_prjna1322038_drug_level_before_after.csv",
        "data/processed/esbl_allele_classification_list.csv",
        "data/processed/supplementary_24aug/summary.csv",
        "data/processed/supplementary_24aug/country_coverage.csv",
        "data/processed/supplementary_24aug/top_bioprojects.csv",
        "data/processed/supplementary_24aug/ecoli_shigella_split.csv",
        "data/processed/supplementary_24aug/klebsiella_groups.csv",
        "data/processed/supplementary_24aug/supp_table1_ast_availability_24aug.csv",
        "data/processed/supplementary_24aug/supp_table2_top5_countries_24aug.csv",
        "data/processed/phase15_esbl_catalog_allele_audit.csv",
        "data/processed/phase15_unmatched_catalog_tokens.csv",
        "data/processed/phase15_ceftriaxone_esbl_catalog_gp.csv",
        "data/processed/phase15_esbl_def_c_vs_b_changes.csv",
        "data/processed/phase15_carbapenemase_catalog_allele_audit.csv",
        "data/processed/phase15_meropenem_carbapenem_catalog_gp.csv",
        "data/processed/manuscript_tables/table1_global_rest_of_world_comparator.csv",
        "data/processed/phase16_mc038_mc043_audit_and_retraction.csv",
        "data/processed/phase16_carbapenemase_11_changed_isolates.csv",
        "data/processed/phase16_meropenem_carbapenem_old_vs_new_gp.csv",
        "data/processed/phase16_klebsiella_43_discordant_meropenem.csv",
        "data/processed/phase16_klebsiella_43_discordant_summary.csv",
        "data/processed/figure_data/figures_1_to_4_plotted_numbers_source_table.csv",
        "results/figures/figures_1_to_4_plotted_numbers_source_table.csv",
        "docs/working_notes/README.md",
        "release/README.md",
        "results/figures/Figure1_country_total_vs_ast.png",
        "results/figures/Figure1_country_total_vs_ast.svg",
        "results/figures/Figure1_caption.txt",
        "results/figures/Figure2_cumulative_ast_share_by_project.png",
        "results/figures/Figure2_cumulative_ast_share_by_project.svg",
        "results/figures/Figure2_caption.txt",
        "results/figures/Figure3_bioproject_2d_linkage_matrix.png",
        "results/figures/Figure3_bioproject_2d_linkage_matrix.svg",
        "results/figures/Figure3_caption.txt",
        "results/figures/Figure4_prjna1322038_correction_and_gp_agreement.png",
        "results/figures/Figure4_prjna1322038_correction_and_gp_agreement.svg",
        "results/figures/Figure4_caption.txt",
        "results/figures/all_figure_captions.md",
        "data/processed/sha256_checksums.csv",
        "data/processed/numbers_ledger.csv",
        "checksums.sha256",
    ]
    missing = []
    for rel in required_outputs:
        p = BASE_DIR / rel
        if not p.exists():
            missing.append(rel)
    if missing:
        raise AssertionError(f"Missing expected output files: {missing}")
    print(f"  [PASS] All {len(required_outputs)} core deliverable files exist.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the complete Africa AMR AST Audit pipeline.")
    parser.add_argument(
        "--from-filtered",
        action="store_true",
        help="Skip raw TSV streaming (scripts 01-02) if filtered African TSVs already exist, and run scripts 03-16.",
    )
    parser.add_argument(
        "--verify-only",
        action="store_true",
        help="Run the core audit, XML verification, manuscript tables, figures, and checksum scripts (11-16).",
    )
    args = parser.parse_args()
    # Keep parent and child output in order when stdout is redirected to a file
    sys.stdout.reconfigure(line_buffering=True)

    t_start = time.time()
    if not verify_no_absolute_paths():
        sys.exit(1)

    if args.verify_only:
        verify_raw_files(require_raw=False)
        scripts_to_run = PIPELINE_SCRIPTS[10:]  # 11..16
    elif args.from_filtered:
        verify_raw_files(require_raw=False)
        scripts_to_run = PIPELINE_SCRIPTS[2:]   # 03..16
    else:
        if not verify_raw_files(require_raw=True):
            sys.exit(1)
        scripts_to_run = PIPELINE_SCRIPTS       # 01..16

    total = len(scripts_to_run)
    timings = []
    for idx, (sname, desc) in enumerate(scripts_to_run, start=1):
        elapsed = run_script(sname, desc, idx, total)
        timings.append((sname, elapsed))

    verify_outputs()

    total_elapsed = time.time() - t_start
    print("\n" + "=" * 88)
    print(f"SUCCESS: Pipeline execution finished in {total_elapsed:.1f}s")
    print("=" * 88)
    for sname, elapsed in timings:
        print(f"  - scripts/{sname:<52} {elapsed:>6.1f}s")


if __name__ == "__main__":
    main()
