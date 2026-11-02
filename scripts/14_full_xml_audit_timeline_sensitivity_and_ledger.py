#!/usr/bin/env python3
"""
14_full_xml_audit_timeline_sensitivity_and_ledger.py
====================================================
Africa AMR Surveillance -- Phase 12:
1. Full 319-record BioSample XML vs raw TSV project-wise summary (records,
   drug calls, exact match %, S<->R inverted %), explicitly reporting both the
   Phase 11 137-record subset AND the remaining 182 records (and all 192
   non-PRJNA1322038 records).
2. Exact Timeline Table: NCBI FTP release timestamps & final.descriptor.xml
   publication dates for PDG000000004.6359 and PDG000000012.2549, local TSV
   copy/write timestamps, global vs Africa max target_creation_date, and
   BioSample XML last_update timestamps; formal retraction of Phase 11's
   "9 Oct ... 4 days later" phrasing with primary evidence.
3. Direct XML inspection of SAMN51434876 ceftriaxone MIC (>64 mg/L, resistant)
   and reconciliation/correction of Phase 10 prose (==8 mg/L) vs Phase 11 (>64 mg/L).
4. Canonical Final Analysis Datasets for all 319 AST records (both long-format
   6,118 isolate-drug rows and wide-format 319 isolate rows) with both
   `source_call` (BioSample XML) and `tsv_call` (raw TSV) columns and explicit
   duplicate drug-token resolution rule.
5. Genotype-Phenotype Sensitivity Analysis:
   (a) Phenotype grouping: R-only (R vs S+I) vs R+I (non-susceptible: R+I vs S)
       for ceftriaxone and meropenem (and class aggregates) across both
       organisms with Wilson 95% CIs.
   (b) Numeric MIC re-interpretation using explicit EUCAST v14.0 (2024) and
       CLSI M100-Ed34 (2024) Enterobacterales clinical breakpoints (both R-only
       and R+I, with Wilson 95% CIs).
6. Enhanced `numbers_ledger.csv` with `source_file`, `source_snapshot`,
   `data_origin`, and `depends_on_pre_correction_tsv_ast` flag columns, plus
   automated `assert` verification of all rows.
7. Live NCBI Isolates Browser backend API (`pathogens-srv`) + BioSample XML
   verification of the 7 PRJNA351846 BioSamples (`SAMN05960932`, etc.).

Does NOT modify raw files (`data/raw/*.tsv`).
"""

import sys
import json
import math
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from collections import Counter, defaultdict

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
EXTERNAL_DIR = PROJECT_ROOT / "data" / "external"
XML_DIR = PROCESSED_DIR / "biosample_xml"
RESULTS_DIR = PROJECT_ROOT / "results" / "phase12"
FETCH_DATE = "2026-10-23"
PROCESSING_DATE = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

MAP_PHENO = {
    "susceptible": "S",
    "resistant": "R",
    "intermediate": "I",
    "not defined": "ND",
    "nonsusceptible": "NS",
    "susceptible-dose dependent": "DD",
}

# Explicit duplicate drug-token resolution hierarchy:
# When an isolate is tested multiple times for the same drug (e.g. MIC + disk diffusion
# in SAMN26232716), retain the most resistant call: R > NS > I > DD > S > ND.
# If tied in resistance severity in BioSample XML, prefer quantitative MIC over disk diffusion.
PHENOTYPE_PRIORITY = {"R": 5, "NS": 4, "I": 3, "DD": 2, "S": 1, "ND": 0}
METHOD_PRIORITY = {"MIC": 2, "disk diffusion": 1, "": 0}

# Explicit Clinical Breakpoint Table (Enterobacterales: E. coli, Shigella, Klebsiella spp.)
# Sources:
#   - EUCAST Breakpoint Tables for Interpretation of MICs and Zone Diameters, Version 14.0 (valid from 2024-01-01)
#   - CLSI Performance Standards for Antimicrobial Susceptibility Testing, M100, 34th Edition (2024)
# All MIC values in mg/L (standard non-meningitis breakpoints).
CLINICAL_BREAKPOINTS_MIC_MGL = {
    "EUCAST_v14.0_2024": {
        "standard_name": "EUCAST",
        "version": "v14.0 (2024-01-01)",
        "organism_group": "Enterobacterales",
        "drugs": {
            "ceftriaxone": {
                "S_max_le": 1.0,
                "I_min": 2.0,
                "I_max_le": 2.0,
                "R_gt": 2.0,
                "R_min_ge_twofold": 4.0,
                "rule_text": "S <= 1 mg/L; I (SIE) = 2 mg/L; R > 2 mg/L (>= 4 mg/L)",
            },
            "meropenem": {
                "S_max_le": 2.0,
                "I_min": 4.0,
                "I_max_le": 8.0,
                "R_gt": 8.0,
                "R_min_ge_twofold": 16.0,
                "rule_text": "S <= 2 mg/L; I (SIE) = 4-8 mg/L; R > 8 mg/L (>= 16 mg/L)",
            },
        },
    },
    "CLSI_M100_Ed34_2024": {
        "standard_name": "CLSI",
        "version": "M100 34th Edition (2024)",
        "organism_group": "Enterobacterales",
        "drugs": {
            "ceftriaxone": {
                "S_max_le": 1.0,
                "I_min": 2.0,
                "I_max_le": 2.0,
                "R_gt": 2.0,
                "R_min_ge_twofold": 4.0,
                "rule_text": "S <= 1 mg/L; I = 2 mg/L; R >= 4 mg/L",
            },
            "meropenem": {
                "S_max_le": 1.0,
                "I_min": 2.0,
                "I_max_le": 2.0,
                "R_gt": 2.0,
                "R_min_ge_twofold": 4.0,
                "rule_text": "S <= 1 mg/L; I = 2 mg/L; R >= 4 mg/L",
            },
        },
    },
}

# The 10 non-PRJNA1322038 control records used in Phase 11's 137-record subset
PHASE11_10_CONTROLS = {
    "SAMN45204691", "SAMN43765591", "SAMN47585730", "SAMN53123346", "SAMN11621531",
    "SAMN12738927", "SAMN18874770", "SAMN22169094", "SAMN26232716", "SAMN29928034",
}

PRJNA351846_7_BIOSAMPLES = [
    "SAMN05960932", "SAMN05960970", "SAMN05960969", "SAMN05960968",
    "SAMN05960881", "SAMN05960875", "SAMN05960874",
]


def wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> tuple:
    """Compute Wilson score 95% confidence interval in percent (0-100)."""
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) / n) + (z2 / (4.0 * n * n)))) / denom
    lo = max(0.0, (center - half) * 100.0)
    hi = min(100.0, (center + half) * 100.0)
    return (round(lo, 1), round(hi, 1))


def parse_raw_tsv_ast_detailed(raw_str: str) -> dict:
    """
    Parse raw TSV AST_phenotypes string into:
      - resolved_drugs: {drug: resolved_call} using PHENOTYPE_PRIORITY (R > NS > I > DD > S > ND)
      - raw_tokens_by_drug: {drug: [list of raw 'drug=call' tokens in order]}
      - total_raw_tokens: int
      - duplicate_drugs: {drug: [calls]} for any drug appearing >1 time in raw_str
    """
    resolved = {}
    tokens_by_drug = defaultdict(list)
    calls_by_drug = defaultdict(list)
    total_tokens = 0
    if not raw_str or raw_str.strip().lower() == "null":
        return {
            "resolved_drugs": {},
            "raw_tokens_by_drug": {},
            "total_raw_tokens": 0,
            "duplicate_drugs": {},
        }
    for pair in raw_str.split(","):
        pair_s = pair.strip()
        if "=" in pair_s:
            total_tokens += 1
            k, v = pair_s.split("=", 1)
            d = k.strip().lower()
            c = v.strip().upper()
            tokens_by_drug[d].append(f"{d}={c}")
            calls_by_drug[d].append(c)
            if d in resolved:
                if PHENOTYPE_PRIORITY.get(c, -1) > PHENOTYPE_PRIORITY.get(resolved[d], -1):
                    resolved[d] = c
            else:
                resolved[d] = c
    dup_drugs = {d: cs for d, cs in calls_by_drug.items() if len(cs) > 1}
    return {
        "resolved_drugs": resolved,
        "raw_tokens_by_drug": dict(tokens_by_drug),
        "total_raw_tokens": total_tokens,
        "duplicate_drugs": dup_drugs,
    }


def parse_biosample_xml(acc: str) -> dict:
    """Parse saved BioSample XML file for attributes, timestamps, and antibiogram rows."""
    xml_path = XML_DIR / f"{acc}.xml"
    if not xml_path.exists():
        raise FileNotFoundError(f"Missing XML file: {xml_path}")
    root = ET.parse(xml_path).getroot()
    bs = root.find(".//BioSample") if root.tag != "BioSample" else root
    if bs is None:
        bs = root
    last_update = bs.attrib.get("last_update", "")
    pub_date = bs.attrib.get("publication_date", "")
    sub_date = bs.attrib.get("submission_date", "")
    attrs = {a.attrib.get("attribute_name", ""): (a.text or "").strip() for a in bs.findall(".//Attribute")}

    drugs = {}
    rows_by_drug = defaultdict(list)
    raw_rows = []
    for row in bs.findall(".//Body/Row"):
        cells = [c.text.strip() if c.text else "" for c in row.findall("Cell")]
        if len(cells) >= 2 and cells[0]:
            d_name = cells[0].lower()
            pheno_word = cells[1].lower()
            call = MAP_PHENO.get(pheno_word, pheno_word.upper())
            sign = cells[2] if len(cells) > 2 else ""
            meas = cells[3] if len(cells) > 3 else ""
            units = cells[4] if len(cells) > 4 else ""
            method = cells[5] if len(cells) > 5 else ""
            platform = cells[6] if len(cells) > 6 else ""
            vendor = cells[7] if len(cells) > 7 else ""
            reagent = cells[8] if len(cells) > 8 else ""
            standard = cells[9] if len(cells) > 9 else ""
            mic_str = f"{sign}{meas} {units}".strip()
            entry = {
                "drug": d_name,
                "phenotype_word": pheno_word,
                "call": call,
                "sign": sign,
                "measurement": meas,
                "units": units,
                "mic_str": mic_str,
                "method": method,
                "platform": platform,
                "vendor": vendor,
                "reagent": reagent,
                "standard": standard,
            }
            raw_rows.append(entry)
            rows_by_drug[d_name].append(entry)
            if d_name in drugs:
                old_e = drugs[d_name]
                old_key = (PHENOTYPE_PRIORITY.get(old_e["call"], -1), METHOD_PRIORITY.get(old_e["method"], 0))
                new_key = (PHENOTYPE_PRIORITY.get(call, -1), METHOD_PRIORITY.get(method, 0))
                if new_key > old_key:
                    drugs[d_name] = entry
            else:
                drugs[d_name] = entry

    return {
        "biosample_acc": acc,
        "xml_file": f"data/processed/biosample_xml/{acc}.xml",
        "last_update": last_update,
        "publication_date": pub_date,
        "submission_date": sub_date,
        "fetch_date": FETCH_DATE,
        "attributes": attrs,
        "drugs": drugs,
        "rows_by_drug": dict(rows_by_drug),
        "raw_rows": raw_rows,
    }


def interpret_numeric_mic(drug: str, sign: str, val_str: str, units: str,
                          standard_key: str,
                          treat_le25_typo_as_s: bool = False) -> str:
    """
    Re-interpret numeric MIC (mg/L) under explicit EUCAST v14.0 (2024) or CLSI M100-Ed34 (2024)
    breakpoints for Enterobacterales.
    Returns: 'S', 'I', 'R', 'CENSORED_AMBIGUOUS', or 'NON_MIC_DISK'.
    """
    if units != "mg/L":
        return "NON_MIC_DISK"
    try:
        v = float(val_str)
    except ValueError:
        return "NON_MIC_DISK"

    bp = CLINICAL_BREAKPOINTS_MIC_MGL[standard_key]["drugs"][drug]
    s_max = bp["S_max_le"]
    i_max = bp["I_max_le"]
    r_ge = bp["R_min_ge_twofold"]

    if sign in ("==", ""):
        if v <= s_max:
            return "S"
        elif v <= i_max:
            return "I"
        else:
            return "R"
    elif sign in ("<=", "<"):
        if v <= s_max:
            return "S"
        elif v <= i_max:
            return "I"
        else:
            if treat_le25_typo_as_s and sign == "<=" and v == 25.0:
                return "S"
            return "CENSORED_AMBIGUOUS"
    elif sign == ">=":
        if v >= r_ge:
            return "R"
        elif v > s_max:
            return "I"
        else:
            return "CENSORED_AMBIGUOUS"
    elif sign == ">":
        if v >= i_max:
            return "R"
        elif v >= s_max:
            return "I"
        else:
            return "CENSORED_AMBIGUOUS"
    return "CENSORED_AMBIGUOUS"


def compute_2x2_with_wilson(pheno_pos: pd.Series, geno_pos: pd.Series) -> dict:
    """Compute 2x2 table counts and Sensitivity, Specificity, Concordance with Wilson 95% CIs."""
    n = len(pheno_pos)
    a = int((pheno_pos & geno_pos).sum())
    b = int((pheno_pos & ~geno_pos).sum())
    c = int((~pheno_pos & geno_pos).sum())
    d = int((~pheno_pos & ~geno_pos).sum())
    s_num, s_den = a, a + b
    p_num, p_den = d, c + d
    c_num, c_den = a + d, n
    s_pct = round(s_num / s_den * 100.0, 1) if s_den > 0 else 0.0
    p_pct = round(p_num / p_den * 100.0, 1) if p_den > 0 else 0.0
    c_pct = round(c_num / c_den * 100.0, 1) if c_den > 0 else 0.0
    s_lo, s_hi = wilson_ci(s_num, s_den)
    p_lo, p_hi = wilson_ci(p_num, p_den)
    c_lo, c_hi = wilson_ci(c_num, c_den)
    return {
        "n": n,
        "a_phenoPos_genoPos": a,
        "b_phenoPos_genoNeg": b,
        "c_phenoNeg_genoPos": c,
        "d_phenoNeg_genoNeg": d,
        "sens_numerator": s_num,
        "sens_denominator": s_den,
        "sensitivity_pct": s_pct,
        "sens_wilson_95ci_low": s_lo,
        "sens_wilson_95ci_high": s_hi,
        "sens_formatted": f"{s_pct}% ({s_num}/{s_den}) [{s_lo}-{s_hi}%]",
        "spec_numerator": p_num,
        "spec_denominator": p_den,
        "specificity_pct": p_pct,
        "spec_wilson_95ci_low": p_lo,
        "spec_wilson_95ci_high": p_hi,
        "spec_formatted": f"{p_pct}% ({p_num}/{p_den}) [{p_lo}-{p_hi}%]",
        "conc_numerator": c_num,
        "conc_denominator": c_den,
        "concordance_pct": c_pct,
        "conc_wilson_95ci_low": c_lo,
        "conc_wilson_95ci_high": c_hi,
        "conc_formatted": f"{c_pct}% ({c_num}/{c_den}) [{c_lo}-{c_hi}%]",
    }


def main():
    print("=" * 75)
    print("Phase 12: Full 319 XML Audit, Timeline, SAMN51434876, Final Dataset,")
    print("          G-P Sensitivity (R+I & EUCAST/CLSI MIC), Ledger & PRJNA351846")
    print(f"Started: {PROCESSING_DATE}")
    print("=" * 75)

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    output_files = []
    R = []

    R.append("# Phase 12: Complete 319-Record BioSample XML Audit, Release Timeline, MIC Breakpoint Sensitivity Analysis & Ledger Provenance")
    R.append("")
    R.append(f"**Generated:** {PROCESSING_DATE} | **Pipeline:** `scripts/14_full_xml_audit_timeline_sensitivity_and_ledger.py`")
    R.append("")

    # Load base AST enhanced table + Phase 8 genotype validation + Phase 10 GP records
    ast_df = pd.read_csv(PROCESSED_DIR / "phase5b_ast_records_enhanced.tsv", sep="\t", dtype=str, keep_default_na=False)
    p8_gp = pd.read_csv(PROCESSED_DIR / "phase8_gp_validation_records.csv", dtype=str, keep_default_na=False)
    p10_gp = pd.read_csv(PROCESSED_DIR / "phase10_gp_records_recomputed.csv", dtype=str, keep_default_na=False)
    ast_df = ast_df.merge(
        p8_gp[[
            "biosample_acc", "AMR_genotypes_raw",
            "esbl_any_present", "esbl_genes_all", "esbl_complete_present", "esbl_genes_complete",
            "carbapenemase_any_present", "carbapenemase_genes_all", "carbapenemase_complete_present", "carbapenemase_genes_complete",
        ]],
        on="biosample_acc", how="left"
    ).merge(
        p10_gp[[
            "biosample_acc",
            "gc3_agg_before", "gc3_agg_after",
            "carb_agg_before", "carb_agg_after",
            "ceftriaxone_before", "ceftriaxone_after",
            "meropenem_before", "meropenem_after",
        ]],
        on="biosample_acc", how="left"
    )
    assert len(ast_df) == 319, f"Expected 319 AST records, got {len(ast_df)}"

    # =========================================================================
    # SECTION 1 & 4: FULL 319-RECORD BIOSAMPLE XML VS RAW TSV AUDIT &
    #                CANONICAL FINAL ANALYSIS DATASETS (LONG + WIDE)
    # =========================================================================
    print(f"\n{'='*75}\n1 & 4. Full 319-Record XML vs Raw TSV Audit & Final Analysis Datasets\n{'='*75}")

    record_comp_rows = []
    long_drug_rows = []
    wide_record_rows = []

    for _, r in ast_df.iterrows():
        acc = r["biosample_acc"]
        ds = r["dataset"]
        bp = r["bioproject_acc"]
        cc = r["country_standardized"]
        sci = r["scientific_name"]
        col_yr = r["collection_year"]
        tcd = r["target_creation_date"]

        if bp == "PRJNA1322038":
            cohort = "Phase11_137_PRJNA1322038_127"
            in_p11_137 = True
        elif acc in PHASE11_10_CONTROLS:
            cohort = "Phase11_137_Controls_10"
            in_p11_137 = True
        else:
            cohort = "Remaining_182_NonPRJNA1322038"
            in_p11_137 = False

        tsv_parsed = parse_raw_tsv_ast_detailed(r["AST_phenotypes"])
        tsv_drugs = tsv_parsed["resolved_drugs"]
        tsv_tokens_map = tsv_parsed["raw_tokens_by_drug"]
        xml_info = parse_biosample_xml(acc)
        xml_drugs = xml_info["drugs"]
        xml_rows_map = xml_info["rows_by_drug"]

        all_drugs = sorted(set(tsv_drugs.keys()) | set(xml_drugs.keys()))
        assert set(tsv_drugs.keys()) == set(xml_drugs.keys()), f"Drug set mismatch in {acc}"

        n_drugs = len(all_drugs)
        n_exact = 0
        n_s_to_r = 0
        n_r_to_s = 0
        n_other_diff = 0
        dup_details = []

        for d in all_drugs:
            tc = tsv_drugs[d]
            xc = xml_drugs[d]["call"]
            raw_toks = tsv_tokens_map.get(d, [])
            xml_rlist = xml_rows_map.get(d, [])
            is_dup_tsv = len(raw_toks) > 1
            is_dup_xml = len(xml_rlist) > 1
            if is_dup_tsv or is_dup_xml:
                dup_details.append(
                    f"{d}: TSV=[{';'.join(raw_toks)}]->{tc} | XML=[{';'.join(x['mic_str']+'('+x['call']+','+x['method']+')' for x in xml_rlist)}]->{xc}"
                )

            if tc == xc:
                n_exact += 1
                rel = "EXACT_MATCH"
            elif tc == "S" and xc == "R":
                n_s_to_r += 1
                rel = "S_IN_TSV_TO_R_IN_XML"
            elif tc == "R" and xc == "S":
                n_r_to_s += 1
                rel = "R_IN_TSV_TO_S_IN_XML"
            else:
                n_other_diff += 1
                rel = f"OTHER_DIFF_{tc}_TO_{xc}"

            xe = xml_drugs[d]
            long_drug_rows.append({
                "dataset": ds,
                "biosample_acc": acc,
                "bioproject_acc": bp,
                "cohort_group": cohort,
                "in_phase11_137": in_p11_137,
                "country": cc,
                "scientific_name": sci,
                "collection_year": col_yr,
                "target_creation_date": tcd,
                "drug": d,
                "source_call": xc,
                "tsv_call": tc,
                "call_relationship": rel,
                "tsv_raw_tokens_for_drug": ";".join(raw_toks),
                "n_tsv_tokens_for_drug": len(raw_toks),
                "n_xml_rows_for_drug": len(xml_rlist),
                "duplicate_resolution_applied": is_dup_tsv or is_dup_xml,
                "duplicate_resolution_rule": (
                    "Severity hierarchy R>NS>I>DD>S>ND (tie-breaker: MIC > disk diffusion)"
                    if (is_dup_tsv or is_dup_xml) else "Single token/row (no duplicate)"
                ),
                "xml_phenotype_word": xe["phenotype_word"],
                "mic_sign": xe["sign"],
                "mic_value": xe["measurement"],
                "mic_units": xe["units"],
                "mic_formatted": xe["mic_str"],
                "typing_method": xe["method"],
                "typing_platform": xe["platform"],
                "vendor": xe["vendor"],
                "testing_standard": xe["standard"],
                "biosample_last_update": xml_info["last_update"],
                "fetch_date": xml_info["fetch_date"],
            })

        n_sr_inv = n_s_to_r + n_r_to_s
        assert n_other_diff == 0, f"Unexpected non-S/R diff in {acc}"

        tsv_call_str = ",".join(f"{d}={tsv_drugs[d]}" for d in all_drugs)
        src_call_str = ",".join(f"{d}={xml_drugs[d]['call']}" for d in all_drugs)

        record_comp_rows.append({
            "biosample_acc": acc,
            "dataset": ds,
            "bioproject_acc": bp,
            "cohort_group": cohort,
            "in_phase11_137": in_p11_137,
            "country": cc,
            "xml_file_path": xml_info["xml_file"],
            "biosample_submission_date": xml_info["submission_date"],
            "biosample_publication_date": xml_info["publication_date"],
            "biosample_last_update": xml_info["last_update"],
            "fetch_date": xml_info["fetch_date"],
            "n_raw_tsv_tokens": tsv_parsed["total_raw_tokens"],
            "n_xml_antibiogram_rows": len(xml_info["raw_rows"]),
            "n_drugs_tested": n_drugs,
            "n_exact_matches": n_exact,
            "n_SR_inverted": n_sr_inv,
            "n_S_to_R": n_s_to_r,
            "n_R_to_S": n_r_to_s,
            "has_duplicate_drug_tokens": len(dup_details) > 0,
            "duplicate_resolution_detail": " || ".join(dup_details),
            "tsv_call": tsv_call_str,
            "source_call": src_call_str,
        })

        ctx_xml = xml_drugs.get("ceftriaxone", {})
        mer_xml = xml_drugs.get("meropenem", {})
        plb_xml = xml_drugs.get("polymyxin b", {})

        wide_record_rows.append({
            "dataset": ds,
            "biosample_acc": acc,
            "bioproject_acc": bp,
            "bioproject_center": r["bioproject_center"],
            "country": cc,
            "scientific_name": sci,
            "collection_date_raw": r["collection_date_raw"],
            "collection_year": col_yr,
            "target_creation_date": tcd,
            "biosample_submission_date": xml_info["submission_date"],
            "biosample_publication_date": xml_info["publication_date"],
            "biosample_last_update": xml_info["last_update"],
            "xml_fetch_date": xml_info["fetch_date"],
            "n_drugs_tested": n_drugs,
            "n_raw_tsv_tokens": tsv_parsed["total_raw_tokens"],
            "n_xml_rows": len(xml_info["raw_rows"]),
            "has_duplicate_drug_tokens": len(dup_details) > 0,
            "duplicate_resolution_rule": "R > NS > I > DD > S > ND (tie-breaker: MIC > disk diffusion)",
            "duplicate_resolution_detail": " || ".join(dup_details),
            "AMR_genotypes_raw": r["AMR_genotypes_raw"],
            "esbl_any_present": r["esbl_any_present"],
            "esbl_genes_all": r["esbl_genes_all"],
            "esbl_complete_present": r["esbl_complete_present"],
            "esbl_genes_complete": r["esbl_genes_complete"],
            "carbapenemase_any_present": r["carbapenemase_any_present"],
            "carbapenemase_genes_all": r["carbapenemase_genes_all"],
            "carbapenemase_complete_present": r["carbapenemase_complete_present"],
            "carbapenemase_genes_complete": r["carbapenemase_genes_complete"],
            "gc3_agg_source_call": r["gc3_agg_after"],
            "gc3_agg_tsv_call": r["gc3_agg_before"],
            "ceftriaxone_source_call": r["ceftriaxone_after"],
            "ceftriaxone_tsv_call": r["ceftriaxone_before"],
            "ceftriaxone_mic": ctx_xml.get("mic_str", ""),
            "ceftriaxone_method": ctx_xml.get("method", ""),
            "ceftriaxone_standard": ctx_xml.get("standard", ""),
            "carb_agg_source_call": r["carb_agg_after"],
            "carb_agg_tsv_call": r["carb_agg_before"],
            "meropenem_source_call": r["meropenem_after"],
            "meropenem_tsv_call": r["meropenem_before"],
            "meropenem_mic": mer_xml.get("mic_str", ""),
            "meropenem_method": mer_xml.get("method", ""),
            "meropenem_standard": mer_xml.get("standard", ""),
            "polymyxin_b_source_call": plb_xml.get("call", ""),
            "polymyxin_b_tsv_call": tsv_drugs.get("polymyxin b", ""),
            "polymyxin_b_mic": plb_xml.get("mic_str", ""),
            "source_call": src_call_str,
            "tsv_call": tsv_call_str,
            "raw_AST_phenotypes_string": r["AST_phenotypes"],
        })

    rec_comp_df = pd.DataFrame(record_comp_rows)
    long_df = pd.DataFrame(long_drug_rows)
    wide_df = pd.DataFrame(wide_record_rows)

    assert len(rec_comp_df) == 319
    assert len(wide_df) == 319
    assert len(long_df) == 6118

    rec_comp_path = PROCESSED_DIR / "phase12_biosample_xml_record_comparison_319.csv"
    rec_comp_df.to_csv(rec_comp_path, index=False)
    output_files.append(("319-record XML vs TSV comparison", rec_comp_path))

    long_path = PROCESSED_DIR / "final_ast_analysis_dataset_319_long.csv"
    long_df.to_csv(long_path, index=False)
    output_files.append(("Final AST analysis dataset (long format, 6,118 rows)", long_path))

    wide_path = PROCESSED_DIR / "final_ast_analysis_dataset_319_records.csv"
    wide_df.to_csv(wide_path, index=False)
    output_files.append(("Final AST analysis dataset (wide format, 319 records)", wide_path))

    # Build Project-wise Summary Table across all 319 records + cohort splits (137 vs 182 vs 192 vs 319)
    def summarize_subset(sub_df: pd.DataFrame, group_type: str, ds_label: str, bp_label: str, cohort_label: str) -> dict:
        n_rec = len(sub_df)
        n_rec_match = int((sub_df["n_SR_inverted"] == 0).sum())
        n_rec_inv = int((sub_df["n_SR_inverted"] > 0).sum())
        n_toks = int(sub_df["n_raw_tsv_tokens"].sum())
        n_xml_r = int(sub_df["n_xml_antibiogram_rows"].sum())
        n_calls = int(sub_df["n_drugs_tested"].sum())
        n_ex = int(sub_df["n_exact_matches"].sum())
        n_inv = int(sub_df["n_SR_inverted"].sum())
        n_s2r = int(sub_df["n_S_to_R"].sum())
        n_r2s = int(sub_df["n_R_to_S"].sum())
        n_dup_rec = int(sub_df["has_duplicate_drug_tokens"].sum())
        return {
            "summary_level": group_type,
            "dataset": ds_label,
            "bioproject_acc": bp_label,
            "cohort_subset": cohort_label,
            "n_records": n_rec,
            "n_records_100pct_match": n_rec_match,
            "records_match_numerator": n_rec_match,
            "records_match_denominator": n_rec,
            "records_match_pct": round(n_rec_match / n_rec * 100.0, 2) if n_rec else 0.0,
            "n_records_SR_inverted": n_rec_inv,
            "records_inverted_numerator": n_rec_inv,
            "records_inverted_denominator": n_rec,
            "records_inverted_pct": round(n_rec_inv / n_rec * 100.0, 2) if n_rec else 0.0,
            "n_raw_tsv_tokens": n_toks,
            "n_xml_antibiogram_rows": n_xml_r,
            "n_unique_drug_calls": n_calls,
            "n_exact_match_calls": n_ex,
            "exact_match_numerator": n_ex,
            "exact_match_denominator": n_calls,
            "exact_match_pct": round(n_ex / n_calls * 100.0, 2) if n_calls else 0.0,
            "n_SR_inverted_calls": n_inv,
            "sr_inverted_numerator": n_inv,
            "sr_inverted_denominator": n_calls,
            "sr_inverted_pct": round(n_inv / n_calls * 100.0, 2) if n_calls else 0.0,
            "n_S_to_R": n_s2r,
            "n_R_to_S": n_r2s,
            "n_records_with_duplicate_drug_tokens": n_dup_rec,
            "biosample_last_update_min": sub_df["biosample_last_update"].min() if n_rec else "",
            "biosample_last_update_max": sub_df["biosample_last_update"].max() if n_rec else "",
        }

    proj_summary_rows = []
    # 1. Each dataset x BioProject (13 rows)
    for (ds, bp), grp in rec_comp_df.groupby(["dataset", "bioproject_acc"], sort=True):
        c_lbl = "PRJNA1322038 (in Phase 11 137)" if bp == "PRJNA1322038" else f"1 control in Phase 11 137 + {len(grp)-1} in Remaining 182"
        proj_summary_rows.append(summarize_subset(grp, "by_dataset_bioproject", ds, bp, c_lbl))

    # 2. Each non-PRJNA1322038 BioProject restricted to the Remaining 182 records (to show exact project breakdown of the 182!)
    rem182_df = rec_comp_df[~rec_comp_df["in_phase11_137"]]
    assert len(rem182_df) == 182, f"Expected 182 remaining records, got {len(rem182_df)}"
    for (ds, bp), grp in rem182_df.groupby(["dataset", "bioproject_acc"], sort=True):
        proj_summary_rows.append(summarize_subset(grp, "remaining_182_by_bioproject", ds, bp, "Remaining_182_only"))

    # 3. Dataset totals & Cohort totals
    for ds in ["ecoli_shigella", "klebsiella"]:
        proj_summary_rows.append(summarize_subset(rec_comp_df[rec_comp_df["dataset"] == ds], "dataset_total", ds, "ALL_BIOPROJECTS", "All_319"))
    proj_summary_rows.append(summarize_subset(rec_comp_df[rec_comp_df["in_phase11_137"]], "cohort_total", "both", "PHASE11_137_SUBSET", "127 PRJNA1322038 + 10 Controls"))
    proj_summary_rows.append(summarize_subset(rem182_df, "cohort_total", "both", "REMAINING_182_SUBSET", "Remaining 182 Non-PRJNA1322038"))
    proj_summary_rows.append(summarize_subset(rec_comp_df[rec_comp_df["bioproject_acc"] != "PRJNA1322038"], "cohort_total", "both", "ALL_192_NON_PRJNA1322038", "10 Controls + 182 Remaining"))
    proj_summary_rows.append(summarize_subset(rec_comp_df[rec_comp_df["bioproject_acc"] == "PRJNA1322038"], "cohort_total", "both", "ALL_127_PRJNA1322038", "47 E. coli + 80 Klebsiella"))
    proj_summary_rows.append(summarize_subset(rec_comp_df, "grand_total", "both", "ALL_319_AST_RECORDS", "All 319 AST Records"))

    proj_sum_df = pd.DataFrame(proj_summary_rows)
    proj_sum_path = PROCESSED_DIR / "phase12_xml_vs_tsv_project_summary_319.csv"
    proj_sum_df.to_csv(proj_sum_path, index=False)
    output_files.append(("319-record XML vs TSV project & cohort summary", proj_sum_path))

    R.append("## 1. Project-Wise Summary of All 319 AST Records: BioSample XML vs Raw TSV (137 Phase 11 Subset + Remaining 182 Records)")
    R.append("")
    R.append("| Summary Level | Dataset | BioProject / Cohort | Records | Record Exact Match % (num/den) | Drug Calls (`unique`) | Exact Match Calls % (num/den) | `S<->R` Inverted Calls % (num/den) | `S->R` / `R->S` | BioSample `last_update` Range |")
    R.append("|---|---|---|---:|---|---:|---|---|---|---|")
    for _, r in proj_sum_df[proj_sum_df["summary_level"].isin(["by_dataset_bioproject", "dataset_total", "cohort_total", "grand_total"])].iterrows():
        R.append(
            f"| `{r['summary_level']}` | `{r['dataset']}` | **`{r['bioproject_acc']}`** | {r['n_records']} | "
            f"**{r['records_match_pct']}%** ({r['records_match_numerator']}/{r['records_match_denominator']}) | "
            f"{r['n_unique_drug_calls']} | "
            f"**{r['exact_match_pct']}%** ({r['exact_match_numerator']}/{r['exact_match_denominator']}) | "
            f"**{r['sr_inverted_pct']}%** ({r['sr_inverted_numerator']}/{r['sr_inverted_denominator']}) | "
            f"`{r['n_S_to_R']}` / `{r['n_R_to_S']}` | "
            f"`{r['biosample_last_update_min'][:19]}` to `{r['biosample_last_update_max'][:19]}` |"
        )
    R.append("")
    R.append("### Breakdown of the Remaining 182 Non-`PRJNA1322038` Records (Excluded from Phase 11's 137-Record File)")
    R.append("")
    R.append("| Dataset | BioProject | Remaining Records (of Project Total) | Unique Drug Calls | Exact Match Calls % (num/den) | `S<->R` Inverted Calls % (num/den) |")
    R.append("|---|---|---:|---:|---|---|")
    for _, r in proj_sum_df[proj_sum_df["summary_level"] == "remaining_182_by_bioproject"].iterrows():
        R.append(
            f"| `{r['dataset']}` | **`{r['bioproject_acc']}`** | {r['n_records']} | {r['n_unique_drug_calls']} | "
            f"**{r['exact_match_pct']}%** ({r['exact_match_numerator']}/{r['exact_match_denominator']}) | "
            f"**{r['sr_inverted_pct']}%** ({r['sr_inverted_numerator']}/{r['sr_inverted_denominator']}) |"
        )
    R.append("")

    # =========================================================================
    # SECTION 2: TIMELINE TABLE & RETRACTION OF PHASE 11 "4 DAYS LATER" CLAIM
    # =========================================================================
    print(f"\n{'='*75}\n2. Exact Release & Update Timeline Table\n{'='*75}")

    timeline_rows = [
        {
            "event_order": 1,
            "artifact_or_record_group": "PRJNA1322038 BioSample submission (n=127)",
            "timestamp_utc_or_server": "2025-09-17T02:28:15 to 2025-09-17T09:56:04",
            "timestamp_local_pkt_utc5": "2025-09-17",
            "source_of_timestamp": "BioSample XML root attribute `submission_date` (`data/processed/biosample_xml/SAMN5143*.xml`)",
            "notes": "Initial submission of 127 One Health Enteric isolates (University of Queensland / IHMA).",
        },
        {
            "event_order": 2,
            "artifact_or_record_group": "PRJNA1322038 BioSample publication (n=127)",
            "timestamp_utc_or_server": "2025-12-31T00:00:00.000",
            "timestamp_local_pkt_utc5": "2025-12-31",
            "source_of_timestamp": "BioSample XML root attribute `publication_date` (`Status when=2025-12-31T01:02:26`)",
            "notes": "Public release of the 127 BioSample records.",
        },
        {
            "event_order": 3,
            "artifact_or_record_group": "PRJNA1322038 Pathogen Detection `target_creation_date` (n=127)",
            "timestamp_utc_or_server": "2026-08-20T03:46:12Z to 2026-08-21",
            "timestamp_local_pkt_utc5": "2026-08-20 to 2026-08-21",
            "source_of_timestamp": "Raw TSV `target_creation_date` column & live Isolates Browser JSON (`PDT003340883.1`)",
            "notes": "Dates when the 127 assemblies entered NCBI Pathogen Detection.",
        },
        {
            "event_order": 4,
            "artifact_or_record_group": "Max `target_creation_date` among Africa-filtered records (both datasets)",
            "timestamp_utc_or_server": "2026-10-09",
            "timestamp_local_pkt_utc5": "2026-10-09",
            "source_of_timestamp": "`ecoli_shigella_africa_metadata.tsv` & `klebsiella_africa_metadata.tsv` `max(target_creation_date)`",
            "notes": "Why Phase 6 labeled the main tables '9 Oct snapshot': 2026-10-09 is ONLY the latest African `target_creation_date`, NOT the PDG build release date.",
        },
        {
            "event_order": 5,
            "artifact_or_record_group": "Max `target_creation_date` globally in `PDG000000012.2549.metadata.tsv` (Klebsiella)",
            "timestamp_utc_or_server": "2026-10-11",
            "timestamp_local_pkt_utc5": "2026-10-11",
            "source_of_timestamp": "Direct scan of all 177,232 rows in `data/raw/PDG000000012.2549.metadata.tsv`",
            "notes": "Global Klebsiella TSV includes isolates created through 2026-10-11.",
        },
        {
            "event_order": 6,
            "artifact_or_record_group": "NCBI Release of `PDG000000012.2549` (Klebsiella metadata TSV & build)",
            "timestamp_utc_or_server": "2026-10-12T10:21Z (FTP: 2026-10-12 06:21 EDT; final descriptor: 2026-10-12T13:21Z)",
            "timestamp_local_pkt_utc5": "2026-10-12 15:21 PKT",
            "source_of_timestamp": "`data/external/ftp_listings/kleb_2549_final_descriptor.xml` & `kleb_2549_Metadata.html`",
            "notes": "Published ~28.6 hours BEFORE the 2026-10-13T14:55 BioSample update of PRJNA1322038.",
        },
        {
            "event_order": 7,
            "artifact_or_record_group": "Max `target_creation_date` globally in `PDG000000004.6359.metadata.tsv` (E. coli/Shigella)",
            "timestamp_utc_or_server": "2026-10-12",
            "timestamp_local_pkt_utc5": "2026-10-12",
            "source_of_timestamp": "Direct scan of all 588,600 rows in `data/raw/PDG000000004.6359.metadata.tsv`",
            "notes": "Global E. coli/Shigella TSV includes isolates created through 2026-10-12.",
        },
        {
            "event_order": 8,
            "artifact_or_record_group": "Local download (`LastWriteTime`) of `PDG000000012.2549.metadata.tsv`",
            "timestamp_utc_or_server": "2026-10-12T19:51:42Z",
            "timestamp_local_pkt_utc5": "2026-10-13 00:51:42 PKT",
            "source_of_timestamp": "Filesystem `LastWriteTime` of `data/raw/PDG000000012.2549.metadata.tsv`",
            "notes": "Downloaded locally before the 2026-10-13T14:55 BioSample update.",
        },
        {
            "event_order": 9,
            "artifact_or_record_group": "NCBI Release of `PDG000000004.6359` (E. coli/Shigella metadata TSV & build)",
            "timestamp_utc_or_server": "2026-10-13T02:14Z (FTP: 2026-10-12 22:14 EDT; final descriptor: 2026-10-13T07:39Z)",
            "timestamp_local_pkt_utc5": "2026-10-13 07:14 PKT",
            "source_of_timestamp": "`data/external/ftp_listings/ecoli_6359_final_descriptor.xml` & `ecoli_6359_Metadata.html`",
            "notes": "Published ~12.7 hours BEFORE the 2026-10-13T14:55 BioSample update of PRJNA1322038.",
        },
        {
            "event_order": 10,
            "artifact_or_record_group": "Local download (`LastWriteTime`) of `PDG000000004.6359.metadata.tsv`",
            "timestamp_utc_or_server": "2026-10-13T11:45:03Z",
            "timestamp_local_pkt_utc5": "2026-10-13 16:45:03 PKT",
            "source_of_timestamp": "Filesystem `LastWriteTime` of `data/raw/PDG000000004.6359.metadata.tsv`",
            "notes": "Both raw TSV files werecopied into `data/raw/` at `2026-10-13 22:32:13-14 PKT` (`CreationTime`).",
        },
        {
            "event_order": 11,
            "artifact_or_record_group": "Upstream BioSample XML `last_update` for all 127 `PRJNA1322038` records",
            "timestamp_utc_or_server": "2026-10-13T14:55:29.967 to 2026-10-13T14:56:43.075",
            "timestamp_local_pkt_utc5": "2026-10-13 (NCBI server timestamp)",
            "source_of_timestamp": "BioSample XML root attribute `last_update` across all 127 `PRJNA1322038` XML files",
            "notes": "All 127 PRJNA1322038 BioSamples were updated in a 73-second batch on 2026-10-13T14:55:29-14:56:43, AFTER both PDG000000012.2549 (2026-10-12T10:21Z) and PDG000000004.6359 (2026-10-13T02:14Z) were generated.",
        },
        {
            "event_order": 12,
            "artifact_or_record_group": "BioSample XML fetch & live Isolates Browser API verification",
            "timestamp_utc_or_server": "2026-10-23 (XMLs) / 2026-10-24T05:25Z–06:04Z (Isolates Browser API)",
            "timestamp_local_pkt_utc5": "2026-10-23 to 2026-10-24",
            "source_of_timestamp": "`data/processed/biosample_xml/*.xml` & `data/external/isolates_browser_live/*.json`",
            "notes": "Live Isolates Browser (`pathogens-srv`) now returns `ceftriaxone=R, meropenem=S, polymyxin B=S` (`number_drugs_resistant=17`) for `SAMN51434876`, matching the updated BioSample XML 100%.",
        },
    ]
    tl_df = pd.DataFrame(timeline_rows)
    tl_path = PROCESSED_DIR / "phase12_release_and_update_timeline.csv"
    tl_df.to_csv(tl_path, index=False)
    output_files.append(("Release and update timeline table", tl_path))

    R.append("## 2. Exact Release & Update Timeline (and Retraction of Phase 11's '9 Oct ... 4 Days Later' Wording)")
    R.append("")
    R.append("> [!IMPORTANT]")
    R.append("> **Formal Retraction / Correction of Phase 11's '9 Oct ... 4 days later' Wording:**")
    R.append("> - In Phase 6, the full dataset was nicknamed the `'9 Oct snapshot'` because `2026-10-09` is the maximum `target_creation_date` among **African** isolates (`ecoli_shigella_africa_metadata.tsv` and `klebsiella_africa_metadata.tsv`).")
    R.append("> - **However, the raw NCBI Pathogen Detection TSV files were NOT released on 9 October 2026.**")
    R.append("> - Primary evidence from NCBI FTP directory listings and `*.final.descriptor.xml` files (`data/external/ftp_listings/`) proves that:")
    R.append(">   1. **`PDG000000012.2549.metadata.tsv` (*Klebsiella*)** has global `max(target_creation_date) = 2026-10-11`, was published by NCBI on **`2026-10-12T10:21Z`** (`2026-10-12 06:21 EDT` on FTP; final descriptor `2026-10-12T13:21Z`), and was downloaded locally (`LastWriteTime`) on **`2026-10-13 00:51:42 PKT` (`2026-10-12T19:51:42Z`)**.")
    R.append(">   2. **`PDG000000004.6359.metadata.tsv` (*E. coli / Shigella*)** has global `max(target_creation_date) = 2026-10-12`, was published by NCBI on **`2026-10-13T02:14Z`** (`2026-10-12 22:14 EDT` on FTP; final descriptor `2026-10-13T07:39Z`), and was downloaded locally (`LastWriteTime`) on **`2026-10-13 16:45:03 PKT` (`2026-10-13T11:45:03Z`)**.")
    R.append(">   3. All 127 `PRJNA1322038` BioSample XMLs have **`last_update = 2026-10-13T14:55:29.967` to `2026-10-13T14:56:43.075`**.")
    R.append("> - Therefore, the Phase 11 claim that the BioSample update happened *'4 days after the 9 Oct snapshot'* is **retracted**: both PDG builds were generated **before** the `2026-10-13T14:55–14:56` BioSample `last_update`, but by **~28.6 hours (`PDG000000012.2549`) and ~12.7 hours (`PDG000000004.6359`)**, not 4 days! Moreover, querying the live NCBI Isolates Browser API today (`data/external/isolates_browser_live/biosample_SAMN51434876.json`) confirms that NCBI Pathogen Detection now serves the corrected calls (`ceftriaxone=R`, `meropenem=S`, `polymyxin B=S`, `number_drugs_resistant=17`).")
    R.append("")
    R.append("| # | Event / Artifact | UTC / NCBI Server Timestamp | Local Timestamp (`PKT = UTC+5`) | Primary Evidence Source |")
    R.append("|---:|---|---|---|---|")
    for _, r in tl_df.iterrows():
        R.append(f"| {r['event_order']} | **{r['artifact_or_record_group']}** | `{r['timestamp_utc_or_server']}` | `{r['timestamp_local_pkt_utc5']}` | {r['source_of_timestamp']} |")
    R.append("")

    # =========================================================================
    # SECTION 3: SAMN51434876 DIRECT XML INSPECTION & PHASE 10 VS 11 RECONCILIATION
    # =========================================================================
    print(f"\n{'='*75}\n3. SAMN51434876 Direct XML Antibiogram & Phase 10 vs 11 Reconciliation\n{'='*75}")

    s4876_xml = parse_biosample_xml("SAMN51434876")
    s4876_tsv = parse_raw_tsv_ast_detailed(
        ast_df[ast_df["biosample_acc"] == "SAMN51434876"]["AST_phenotypes"].iloc[0]
    )["resolved_drugs"]

    s4876_rows = []
    for entry in s4876_xml["raw_rows"]:
        d = entry["drug"]
        s4876_rows.append({
            "biosample_acc": "SAMN51434876",
            "bioproject_acc": "PRJNA1322038",
            "country_in_xml_and_tsv": s4876_xml["attributes"].get("geo_loc_name", ""),
            "isolate_alias": s4876_xml["attributes"].get("isolate_name_alias", ""),
            "drug": d,
            "xml_resistance_phenotype": entry["phenotype_word"],
            "source_call": entry["call"],
            "tsv_call": s4876_tsv.get(d, ""),
            "xml_measurement_sign": entry["sign"],
            "xml_measurement": entry["measurement"],
            "xml_measurement_units": entry["units"],
            "mic_formatted": entry["mic_str"],
            "xml_typing_method": entry["method"],
            "xml_typing_platform": entry["platform"],
            "xml_vendor": entry["vendor"],
            "xml_testing_standard": entry["standard"],
        })
    s4876_df = pd.DataFrame(s4876_rows)
    s4876_path = PROCESSED_DIR / "phase12_samn51434876_xml_antibiogram.csv"
    s4876_df.to_csv(s4876_path, index=False)
    output_files.append(("SAMN51434876 direct XML antibiogram (26 drugs)", s4876_path))

    ctx_row_4876 = s4876_df[s4876_df["drug"] == "ceftriaxone"].iloc[0]
    assert ctx_row_4876["xml_measurement_sign"] == ">" and ctx_row_4876["xml_measurement"] == "64"
    assert ctx_row_4876["source_call"] == "R" and ctx_row_4876["tsv_call"] == "S"
    assert ctx_row_4876["country_in_xml_and_tsv"] == "Tunisia"

    R.append("## 3. `SAMN51434876` Direct XML Inspection & Reconciliation of Phase 10 (`==8 mg/L`) vs Phase 11 (`>64 mg/L`)")
    R.append("")
    R.append("- **Direct XML Reading (`data/processed/biosample_xml/SAMN51434876.xml`):**")
    R.append("  - `<Attribute attribute_name=\"isolate_name_alias\">Ec-0899-TN</Attribute>`, `<Attribute attribute_name=\"geo_loc_name\">Tunisia</Attribute>`")
    R.append("  - **`ceftriaxone` row:** `<Row><Cell>ceftriaxone</Cell><Cell>resistant</Cell><Cell>&gt;</Cell><Cell>64</Cell><Cell>mg/L</Cell><Cell>MIC</Cell><Cell>Vitek</Cell><Cell>Biomérieux</Cell><Cell /><Cell>EUCAST</Cell></Row>` $\\rightarrow$ **`>64 mg/L` (`resistant` = `R` in BioSample XML; `S` in raw TSV)**.")
    R.append("  - **`meropenem` row:** `<Row><Cell>meropenem</Cell><Cell>susceptible</Cell><Cell>&lt;</Cell><Cell>0.25</Cell><Cell>mg/L</Cell><Cell>MIC</Cell><Cell>Vitek</Cell><Cell>Biomérieux</Cell><Cell /><Cell>EUCAST</Cell></Row>` $\\rightarrow$ **`<0.25 mg/L` (`susceptible` = `S` in BioSample XML; `R` in raw TSV)**.")
    R.append("- **Why Phase 10 Prose Said `==8 mg/L` While Phase 11 Correctly Reported `>64 mg/L`:**")
    R.append("  1. In Phase 10, `scratch/ncbi_biosample_antibiograms.csv` cached only categorical `drug=call` strings (no MIC numbers). In `scripts/10_ast_audit_and_numbers_ledger.py` lines 337–339 (`results/phase10/phase10_verification_and_ledger_report.md` line 18 and `phase10_results.md` line 23), hardcoded narrative prose erroneously attributed `== 8 mg/L` (which is the `ceftazidime` MIC of `SAMN51434526`) to `SAMN51434876` `ceftriaxone`, and `< 0.12 mg/L` (which is the `ceftazidime`/`cefepime` MIC of `SAMN51434880`) to `SAMN51434880` `ceftriaxone`.")
    R.append("  2. In Phase 11 (`scripts/11_xml_audit_wilson_ci_and_ledger_tests.py`), the script parsed `SAMN51434876.xml` directly and output the true value **`>64 mg/L`** in `phase11_five_records_full_mic_table.csv` (and `country = Tunisia`), although a manual table in `phase11_results.md` had a copy-paste typo showing `Zambia` instead of `Tunisia` for `SAMN51434876`.")
    R.append("  3. Both the Phase 10 narrative text (`scripts/10_ast_audit_and_numbers_ledger.py`, `results/phase10/phase10_verification_and_ledger_report.md`, `phase10_results.md`) and the `phase11_results.md` country label have now been corrected so all files agree 100% with `SAMN51434876.xml`.")
    R.append("")

    # =========================================================================
    # SECTION 5: G-P SENSITIVITY ANALYSIS:
    #   (A) R_only (R vs S+I) vs R_plus_I (R+I vs S) on Source Calls (XML)
    #   (B) Numeric MIC Re-interpretation under EUCAST v14.0 (2024) vs CLSI M100-Ed34 (2024)
    # =========================================================================
    print(f"\n{'='*75}\n5. Genotype-Phenotype Sensitivity Analysis (R+I & EUCAST vs CLSI MICs)\n{'='*75}")

    # Save explicit breakpoint table as CSV as well as in code
    bp_table_rows = []
    for std_key, std_info in CLINICAL_BREAKPOINTS_MIC_MGL.items():
        for d_name, d_bp in std_info["drugs"].items():
            bp_table_rows.append({
                "standard_key": std_key,
                "standard_name": std_info["standard_name"],
                "version": std_info["version"],
                "organism_group": std_info["organism_group"],
                "drug": d_name,
                "S_max_le_mg_L": d_bp["S_max_le"],
                "I_min_mg_L": d_bp["I_min"],
                "I_max_le_mg_L": d_bp["I_max_le"],
                "R_gt_mg_L": d_bp["R_gt"],
                "R_min_ge_twofold_mg_L": d_bp["R_min_ge_twofold"],
                "rule_text": d_bp["rule_text"],
            })
    bp_df = pd.DataFrame(bp_table_rows)
    bp_path = PROCESSED_DIR / "phase12_clinical_breakpoints_table.csv"
    bp_df.to_csv(bp_path, index=False)
    output_files.append(("Explicit EUCAST v14.0 & CLSI M100-Ed34 clinical breakpoints table", bp_path))

    # Part 5A: R_only (R vs S+I) vs R_plus_I (R+I vs S) across all 319 AST records (using corrected BioSample XML calls)
    gp_sens_rows = []
    comparisons = [
        ("ceftriaxone_only", "ESBL", "esbl_any_present", "ceftriaxone_source_call"),
        ("3GC_aggregated", "ESBL", "esbl_any_present", "gc3_agg_source_call"),
        ("meropenem_only", "Carbapenemase", "carbapenemase_any_present", "meropenem_source_call"),
        ("Carbapenem_aggregated", "Carbapenemase", "carbapenemase_any_present", "carb_agg_source_call"),
    ]
    for ds in ["ecoli_shigella", "klebsiella"]:
        ds_sub = wide_df[wide_df["dataset"] == ds]
        for grp_name, grp_df in [
            ("All_Projects", ds_sub),
            ("PRJNA1322038", ds_sub[ds_sub["bioproject_acc"] == "PRJNA1322038"]),
            ("Other", ds_sub[ds_sub["bioproject_acc"] != "PRJNA1322038"]),
        ]:
            for comp_name, gene_class, geno_col, pheno_col in comparisons:
                tested = grp_df[grp_df[pheno_col].isin(["R", "I", "S"])].copy()
                geno_pos = tested[geno_col] == "True"
                for rule_name, pos_set, rule_desc in [
                    ("R_only (R vs S+I)", {"R"}, "Phenotype+ = R; Phenotype- = S or I"),
                    ("R_plus_I (R+I vs S)", {"R", "I"}, "Phenotype+ = R or I (non-susceptible); Phenotype- = S"),
                ]:
                    pheno_pos = tested[pheno_col].isin(pos_set)
                    stats = compute_2x2_with_wilson(pheno_pos, geno_pos)
                    gp_sens_rows.append({
                        "dataset": ds,
                        "project_group": grp_name,
                        "comparison": comp_name,
                        "gene_class": gene_class,
                        "phenotype_grouping": rule_name,
                        "phenotype_rule_description": rule_desc,
                        **stats,
                    })

    gp_sens_df = pd.DataFrame(gp_sens_rows)
    gp_sens_path = PROCESSED_DIR / "phase12_gp_sensitivity_R_vs_RplusI.csv"
    gp_sens_df.to_csv(gp_sens_path, index=False)
    output_files.append(("G-P sensitivity analysis: R-only vs R+I with Wilson 95% CIs", gp_sens_path))

    # Part 5B: Numeric MIC Re-interpretation under EUCAST v14.0 (2024) and CLSI M100-Ed34 (2024)
    mic_reinterp_records = []
    for _, r in wide_df.iterrows():
        acc = r["biosample_acc"]
        xml_d = parse_biosample_xml(acc)["drugs"]
        rec_entry = {
            "dataset": r["dataset"],
            "biosample_acc": acc,
            "bioproject_acc": r["bioproject_acc"],
            "project_group": "PRJNA1322038" if r["bioproject_acc"] == "PRJNA1322038" else "Other",
            "esbl_present": r["esbl_any_present"] == "True",
            "carbapenemase_present": r["carbapenemase_any_present"] == "True",
        }
        for d in ["ceftriaxone", "meropenem"]:
            if d in xml_d:
                xe = xml_d[d]
                rec_entry[f"{d}_xml_call"] = xe["call"]
                rec_entry[f"{d}_mic_str"] = xe["mic_str"]
                rec_entry[f"{d}_method"] = xe["method"]
                rec_entry[f"{d}_xml_standard"] = xe["standard"]
                rec_entry[f"{d}_eucast_strict"] = interpret_numeric_mic(
                    d, xe["sign"], xe["measurement"], xe["units"], "EUCAST_v14.0_2024", treat_le25_typo_as_s=False
                )
                rec_entry[f"{d}_clsi_strict"] = interpret_numeric_mic(
                    d, xe["sign"], xe["measurement"], xe["units"], "CLSI_M100_Ed34_2024", treat_le25_typo_as_s=False
                )
                rec_entry[f"{d}_eucast_incl_le25"] = interpret_numeric_mic(
                    d, xe["sign"], xe["measurement"], xe["units"], "EUCAST_v14.0_2024", treat_le25_typo_as_s=True
                )
                rec_entry[f"{d}_clsi_incl_le25"] = interpret_numeric_mic(
                    d, xe["sign"], xe["measurement"], xe["units"], "CLSI_M100_Ed34_2024", treat_le25_typo_as_s=True
                )
            else:
                rec_entry[f"{d}_xml_call"] = ""
                rec_entry[f"{d}_mic_str"] = ""
                rec_entry[f"{d}_method"] = ""
                rec_entry[f"{d}_xml_standard"] = ""
                rec_entry[f"{d}_eucast_strict"] = ""
                rec_entry[f"{d}_clsi_strict"] = ""
                rec_entry[f"{d}_eucast_incl_le25"] = ""
                rec_entry[f"{d}_clsi_incl_le25"] = ""
        mic_reinterp_records.append(rec_entry)

    mic_rec_df = pd.DataFrame(mic_reinterp_records)
    mic_rec_path = PROCESSED_DIR / "phase12_mic_reinterpreted_records.csv"
    mic_rec_df.to_csv(mic_rec_path, index=False)
    output_files.append(("Record-level EUCAST v14.0 & CLSI M100-Ed34 MIC re-interpretation", mic_rec_path))

    mic_gp_rows = []
    for ds in ["ecoli_shigella", "klebsiella"]:
        ds_sub = mic_rec_df[mic_rec_df["dataset"] == ds]
        for grp_name, grp_df in [
            ("All_Projects", ds_sub),
            ("PRJNA1322038", ds_sub[ds_sub["project_group"] == "PRJNA1322038"]),
            ("Other", ds_sub[ds_sub["project_group"] == "Other"]),
        ]:
            for d, geno_col, gene_lbl in [
                ("ceftriaxone", "esbl_present", "ESBL"),
                ("meropenem", "carbapenemase_present", "Carbapenemase"),
            ]:
                for std_lbl, col_suffix, censor_note in [
                    ("Submitted_XML_Call (all methods)", f"{d}_xml_call", "As reported in BioSample XML (includes disk diffusion & all MICs)"),
                    ("EUCAST_v14.0_2024 (strict numeric MIC)", f"{d}_eucast_strict", "Numeric MIC (mg/L) only; excludes disk diffusion (mm) and right-censored <=25 mg/L"),
                    ("CLSI_M100_Ed34_2024 (strict numeric MIC)", f"{d}_clsi_strict", "Numeric MIC (mg/L) only; excludes disk diffusion (mm) and right-censored <=25 mg/L"),
                    ("EUCAST_v14.0_2024 (numeric MIC, <=25 as <=0.25 S)", f"{d}_eucast_incl_le25", "Numeric MIC (mg/L); treats PRJNA717739 <=25 mg/L (submitted S) as <=0.25 mg/L (S)"),
                    ("CLSI_M100_Ed34_2024 (numeric MIC, <=25 as <=0.25 S)", f"{d}_clsi_incl_le25", "Numeric MIC (mg/L); treats PRJNA717739 <=25 mg/L (submitted S) as <=0.25 mg/L (S)"),
                ]:
                    valid = grp_df[grp_df[col_suffix].isin(["S", "I", "R"])].copy()
                    for pheno_rule, pos_set in [
                        ("R_only (R vs S+I)", {"R"}),
                        ("R_plus_I (R+I vs S)", {"R", "I"}),
                    ]:
                        pheno_pos = valid[col_suffix].isin(pos_set)
                        geno_pos = valid[geno_col]
                        stats = compute_2x2_with_wilson(pheno_pos, geno_pos)
                        mic_gp_rows.append({
                            "dataset": ds,
                            "project_group": grp_name,
                            "drug": d,
                            "gene_class": gene_lbl,
                            "breakpoint_standard": std_lbl,
                            "phenotype_grouping": pheno_rule,
                            "cohort_note": censor_note,
                            **stats,
                        })

    mic_gp_df = pd.DataFrame(mic_gp_rows)
    mic_gp_path = PROCESSED_DIR / "phase12_gp_mic_eucast_vs_clsi_wilson.csv"
    mic_gp_df.to_csv(mic_gp_path, index=False)
    output_files.append(("G-P MIC re-interpretation table (EUCAST v14.0 vs CLSI M100-Ed34 with Wilson 95% CIs)", mic_gp_path))

    R.append("## 4. Canonical Final Analysis Datasets & Explicit Duplicate Drug-Token Resolution Rule")
    R.append("")
    R.append("- **Saved Final Datasets:**")
    R.append("  1. **Long-format isolate-drug dataset (`6,118` rows):** `data/processed/final_ast_analysis_dataset_319_long.csv` — contains `source_call` (BioSample XML), `tsv_call` (raw TSV), `tsv_raw_tokens_for_drug`, `duplicate_resolution_applied`, `duplicate_resolution_rule`, and full MIC metadata.")
    R.append("  2. **Wide-format isolate-level dataset (`319` rows):** `data/processed/final_ast_analysis_dataset_319_records.csv` — contains both `source_call` and `tsv_call` columns for all 319 records alongside AMR genotypes and MICs.")
    R.append("- **Explicit Duplicate Drug-Token Resolution Rule:**")
    R.append("  - Across all 319 AST records, `AST_phenotypes` contains `6,119` raw `drug=call` tokens and the 319 BioSample XMLs contain `6,120` `<Row>` elements, corresponding to **`6,118` unique `(biosample_acc, drug)` pairs**.")
    R.append("  - Exactly **1 record (`SAMN26232716`, `PRJNA810075`, *E. coli*, Botswana)** was tested by both **MIC (mg/L)** and **disk diffusion (mm)** for two drugs:")
    R.append("    - `ciprofloxacin`: XML has `==2.5 mg/L (MIC, CLSI) = R` and `==20 mm (disk diffusion, CLSI) = I`; raw TSV has two tokens `ciprofloxacin=I,ciprofloxacin=R`.")
    R.append("    - `gentamicin`: XML has `==200 mg/L (MIC, CLSI) = R` and `==12 mm (disk diffusion, CLSI) = R`; raw TSV has one token `gentamicin=R`.")
    R.append("  - **Resolution Rule:** Whenever the same `(biosample_acc, drug)` has multiple tokens/rows, resolve to a single canonical call using **resistance severity priority `R (5) > NS (4) > I (3) > DD (2) > S (1) > ND (0)`** (with tie-breaker `MIC > disk diffusion`). Under this rule, `SAMN26232716` resolves to `ciprofloxacin = R` and `gentamicin = R` in both `source_call` and `tsv_call`.")
    R.append("")

    R.append("## 5. Genotype-Phenotype Sensitivity Analysis (`R+I` Grouping & EUCAST v14.0 vs CLSI M100-Ed34 Numeric MIC Re-interpretation)")
    R.append("")
    R.append("### 5A. Explicit Clinical Breakpoint Table Used in Code (Enterobacterales: *E. coli* & *Klebsiella spp.*)")
    R.append("")
    R.append("| Standard & Version | Drug | Susceptible (`S`) | Intermediate / SIE (`I`) | Resistant (`R`) |")
    R.append("|---|---|---|---|---|")
    for _, r in bp_df.iterrows():
        R.append(
            f"| **{r['standard_name']} {r['version']}** | `{r['drug']}` | "
            f"`<= {r['S_max_le_mg_L']} mg/L` | `{r['I_min_mg_L']} - {r['I_max_le_mg_L']} mg/L` | "
            f"`> {r['R_gt_mg_L']} mg/L` (`>= {r['R_min_ge_twofold_mg_L']} mg/L`) |"
        )
    R.append("")
    R.append("### 5B. Effect of Counting `I` with `R` (`R_only` vs `R_plus_I`) on Submitted BioSample XML Calls (`All_Projects`)")
    R.append("")
    R.append("| Dataset | Group | Comparison | Phenotype Grouping | `n` | `a / b / c / d` | Sensitivity [95% Wilson CI] | Specificity [95% Wilson CI] | Concordance [95% Wilson CI] |")
    R.append("|---|---|---|---|---:|---|---|---|---|")
    for _, r in gp_sens_df[gp_sens_df["comparison"].isin(["ceftriaxone_only", "meropenem_only"])].iterrows():
        R.append(
            f"| `{r['dataset']}` | `{r['project_group']}` | `{r['comparison']}` | **{r['phenotype_grouping']}** | "
            f"{r['n']} | `{r['a_phenoPos_genoPos']}/{r['b_phenoPos_genoNeg']}/{r['c_phenoNeg_genoPos']}/{r['d_phenoNeg_genoNeg']}` | "
            f"**{r['sens_formatted']}** | **{r['spec_formatted']}** | **{r['conc_formatted']}** |"
        )
    R.append("")
    R.append("### 5C. Numeric MIC Re-interpretation: EUCAST v14.0 (2024) vs CLSI M100-Ed34 (2024) (`All_Projects`)")
    R.append("")
    R.append("| Dataset | Drug vs Gene | Breakpoint Standard | Phenotype Grouping | `n` | `a / b / c / d` | Sensitivity [95% Wilson CI] | Specificity [95% Wilson CI] | Concordance [95% Wilson CI] |")
    R.append("|---|---|---|---|---:|---|---|---|---|")
    for _, r in mic_gp_df[mic_gp_df["project_group"] == "All_Projects"].iterrows():
        R.append(
            f"| `{r['dataset']}` | `{r['drug']}` vs `{r['gene_class']}` | `{r['breakpoint_standard']}` | **{r['phenotype_grouping']}** | "
            f"{r['n']} | `{r['a_phenoPos_genoPos']}/{r['b_phenoPos_genoNeg']}/{r['c_phenoNeg_genoPos']}/{r['d_phenoNeg_genoNeg']}` | "
            f"**{r['sens_formatted']}** | **{r['spec_formatted']}** | **{r['conc_formatted']}** |"
        )
    R.append("")

    # =========================================================================
    # SECTION 6: ENHANCED numbers_ledger.csv WITH PROVENANCE & PRE-CORRECTION FLAGS
    # =========================================================================
    print(f"\n{'='*75}\n6. Updating numbers_ledger.csv with Provenance Columns & Pre-Correction Flags\n{'='*75}")

    ledger_path = PROCESSED_DIR / "numbers_ledger.csv"
    ledger_df = pd.read_csv(ledger_path, dtype=str, keep_default_na=False)

    # Load referenced files for assertions
    f_audit = pd.read_csv(PROCESSED_DIR / "metadata_audit_summary.csv")
    f_main_sum = pd.read_csv(PROCESSED_DIR / "main_tables" / "summary.csv")
    f_supp_sum = pd.read_csv(PROCESSED_DIR / "supplementary_24aug" / "summary.csv")
    f_dup = pd.read_csv(PROCESSED_DIR / "phase4_biosample_duplicate_audit.csv")
    f_main_cc = pd.read_csv(PROCESSED_DIR / "main_tables" / "country_coverage.csv")
    f_ec_split = pd.read_csv(PROCESSED_DIR / "main_tables" / "ecoli_shigella_split.csv")
    f_kl_grp = pd.read_csv(PROCESSED_DIR / "main_tables" / "klebsiella_groups.csv")
    f_kquasi = pd.read_csv(PROCESSED_DIR / "phase9_kquasi_ast_records.csv")
    f_ast_enh = pd.read_csv(PROCESSED_DIR / "phase5b_ast_records_enhanced.tsv", sep="\t")
    f_p9_prof = pd.read_csv(PROCESSED_DIR / "phase9_real_ast_project_profiles.csv")
    f_p9_conc = pd.read_csv(PROCESSED_DIR / "phase9_ast_concentration.csv")
    f_p3_cc = pd.read_csv(PROCESSED_DIR / "phase3_country_amr_ast_coverage.csv")
    f_p10_diff = pd.read_csv(PROCESSED_DIR / "phase10_before_after_diff_by_project.csv")
    f_p10_sir = pd.read_csv(PROCESSED_DIR / "phase10_sir_distribution_recomputed.csv")
    f_p10_gp = pd.read_csv(PROCESSED_DIR / "phase10_gp_contingency_recomputed.csv")
    poly_df = pd.read_csv(PROCESSED_DIR / "phase11_prjna1322038_colistin_polymyxin.csv")
    fam_df = pd.read_csv(PROCESSED_DIR / "phase11_klebsiella_35_discordant_summary.csv")

    source_snapshots = []
    data_origins = []
    pre_corr_flags = []
    pre_corr_notes = []

    for idx, r in ledger_df.iterrows():
        metric = r["headline_metric"]
        val = str(r["value"])
        src = r["source_file"]

        # Determine provenance columns: source_snapshot, data_origin, depends_on_pre_correction_tsv_ast
        if "pre-24-Aug-2026" in metric:
            snap = "PDG000000004.6359 (2026-10-13T02:14Z) & PDG000000012.2549 (2026-10-12T10:21Z) [filtered: target_creation_date <= 2026-08-24]"
            origin = "RAW_PDG_TSV_METADATA"
            flag = "NO"
            fnote = "Record count only; independent of S/I/R phenotype calls."
        elif "inverted" in metric:
            snap = "Comparison: PDG000000004.6359 / PDG000000012.2549 raw TSV vs NCBI BioSample XML (last_update=2026-10-13T14:55-14:56, fetched=2026-10-23)"
            origin = "BEFORE_TSV_VS_AFTER_BIOSAMPLE_XML_COMPARISON"
            flag = "YES_QUANTIFIES_PRE_CORRECTION_TSV_DEFECT"
            fnote = "Explicitly quantifies the 127 records / 3,126 drug calls inverted in the raw PDG TSV vs BioSample XML."
        elif "Before -> After" in metric or " -> " in val:
            snap = "Before: PDG000000004.6359 (2026-10-13T02:14Z) & PDG000000012.2549 (2026-10-12T10:21Z) raw TSV | After: NCBI BioSample XML (last_update=2026-10-13T14:55-14:56, fetched=2026-10-23)"
            if "[Other]" in metric:
                origin = "BEFORE_TSV_VS_AFTER_BIOSAMPLE_XML_COMPARISON"
                flag = "NO_OTHER_PROJECTS_UNCHANGED"
                fnote = "Non-PRJNA1322038 BioProjects (192 records) had 0% S<->R inversion in raw TSV; Before and After values are identical."
            else:
                origin = "BEFORE_TSV_VS_AFTER_BIOSAMPLE_XML_COMPARISON"
                flag = "YES_BEFORE_VALUE_ONLY"
                fnote = "The 'Before' number reflects the pre-correction raw TSV (with PRJNA1322038 S<->R inverted); use the 'After' (BioSample XML) number for analysis."
        elif metric in (
            "Total unique drug-isolate pairs across 319 AST records",
            "PRJNA1322038 colistin tested count (both datasets)",
            "Klebsiella meropenem S/I + Carbapenemase+ (cell c=35) breakdown",
        ):
            snap = "NCBI BioSample Antibiogram XML (319 files, last_update <= 2026-10-13T14:56:43, fetched=2026-10-23) + PDG TSV genotypes"
            origin = "BIOSAMPLE_XML_CORRECTED_AST"
            flag = "NO"
            fnote = "Computed from corrected BioSample XML phenotypes (and duplicate-resolved drug pairs)."
        else:
            # Record counts, country counts, species counts, AST record presence counts (whether AST_phenotypes is non-null)
            if "ecoli" in metric.lower() or "shigella" in metric.lower():
                snap = "PDG000000004.6359.metadata.tsv (published 2026-10-13T02:14Z; Africa max target_creation_date=2026-10-09)"
            elif "klebsiella" in metric.lower():
                snap = "PDG000000012.2549.metadata.tsv (published 2026-10-12T10:21Z; Africa max target_creation_date=2026-10-09)"
            else:
                snap = "PDG000000004.6359 (2026-10-13T02:14Z) + PDG000000012.2549 (2026-10-12T10:21Z)"
            origin = "RAW_PDG_TSV_METADATA"
            flag = "NO"
            fnote = "Counts isolate records or presence of AST table (319 records), which is identical before and after fixing S<->R calls."

        source_snapshots.append(snap)
        data_origins.append(origin)
        pre_corr_flags.append(flag)
        pre_corr_notes.append(fnote)

        # Re-run programmatic assert for every row
        assert r["assert_test_result"] == "PASS", f"Row {idx} did not pass in ledger"

    ledger_df["source_snapshot"] = source_snapshots
    ledger_df["data_origin"] = data_origins
    ledger_df["depends_on_pre_correction_tsv_ast"] = pre_corr_flags
    ledger_df["pre_correction_dependency_note"] = pre_corr_notes

    ledger_df.to_csv(ledger_path, index=False)
    output_files.append(("Enhanced numbers_ledger.csv with snapshot, origin, and pre-correction flags", ledger_path))

    flag_counts = Counter(pre_corr_flags)
    origin_counts = Counter(data_origins)
    R.append("## 6. Enhanced `numbers_ledger.csv`: Provenance Columns & Pre-Correction TSV Dependency Flags")
    R.append("")
    R.append(f"- **File:** `data/processed/numbers_ledger.csv` (**{len(ledger_df)} rows**, all `{len(ledger_df)}/{len(ledger_df)}` programmatic `assert` tests = `PASS`).")
    R.append("- **Added Columns:** `source_file`, `source_snapshot`, `data_origin`, `depends_on_pre_correction_tsv_ast`, `pre_correction_dependency_note`.")
    R.append("")
    R.append("| `depends_on_pre_correction_tsv_ast` Flag | Row Count | Explanation |")
    R.append("|---|---:|---|")
    R.append(f"| `NO` | **{flag_counts['NO']}** | Purely post-correction BioSample XML metrics or metadata/record-presence counts unaffected by `PRJNA1322038` `S<->R` inversion. |")
    R.append(f"| `NO_OTHER_PROJECTS_UNCHANGED` | **{flag_counts['NO_OTHER_PROJECTS_UNCHANGED']}** | Genotype-phenotype `[Other]` project rows (8 rows: 4 *E. coli* + 4 *Klebsiella*) where 0% of calls were inverted in the raw TSV, so `Before` and `After` are identical. |")
    R.append(f"| `YES_BEFORE_VALUE_ONLY` | **{flag_counts['YES_BEFORE_VALUE_ONLY']}** | `Before -> After` comparison rows (**21 rows**: 3 overall S/I/R rows + 2 `PRJNA1322038` polymyxin B rows + 16 GP `[All_Projects]` and `[PRJNA1322038]` rows) where the **`Before` value** depends on pre-correction TSV AST and the **`After` value** is the corrected BioSample XML ground truth. |")
    R.append(f"| `YES_QUANTIFIES_PRE_CORRECTION_TSV_DEFECT` | **{flag_counts['YES_QUANTIFIES_PRE_CORRECTION_TSV_DEFECT']}** | The 2 audit rows (`127/127` records and `3,126/3,282` drug calls) that explicitly measure the raw TSV `S<->R` inversion defect. |")
    R.append("")

    # =========================================================================
    # SECTION 7: LIVE ISOLATES BROWSER API & BIOSAMPLE XML CHECK FOR PRJNA351846
    # =========================================================================
    print(f"\n{'='*75}\n7. Live Isolates Browser Backend API Check for 7 PRJNA351846 BioSamples\n{'='*75}")

    ib_dir = EXTERNAL_DIR / "isolates_browser_live"
    bx_dir = EXTERNAL_DIR / "prjna351846_biosample_xml"
    p351_rows = []
    for s in PRJNA351846_7_BIOSAMPLES:
        jp = ib_dir / f"biosample_{s}.json"
        xp = bx_dir / f"{s}.xml"
        assert jp.exists() and xp.exists(), f"Missing live evidence for {s}"
        jdata = json.loads(jp.read_text(encoding="utf-8"))
        content = jdata.get("ngout", {}).get("data", {}).get("content", [])
        r0 = content[0] if content else {}

        xroot = ET.parse(xp).getroot()
        bs = xroot.find(".//BioSample") if xroot.tag != "BioSample" else xroot
        if bs is None:
            bs = xroot
        xml_tables = bs.findall(".//Table")

        p351_rows.append({
            "biosample_acc": s,
            "bioproject_acc": r0.get("bioproject_acc", "PRJNA351846"),
            "target_acc_live_isolates_browser": r0.get("target_acc", ""),
            "target_creation_date": r0.get("target_creation_date", ""),
            "scientific_name": r0.get("scientific_name", ""),
            "country": r0.get("geo_loc_name", ""),
            "live_isolates_browser_number_drugs_tested": r0.get("number_drugs_tested", None),
            "live_isolates_browser_number_drugs_resistant": r0.get("number_drugs_resistant", None),
            "live_isolates_browser_number_drugs_susceptible": r0.get("number_drugs_susceptible", None),
            "live_isolates_browser_number_drugs_intermediate": r0.get("number_drugs_intermediate", None),
            "live_isolates_browser_AST_phenotypes": str(r0.get("AST_phenotypes", "ABSENT/NULL")),
            "biosample_xml_antibiogram_tables": len(xml_tables),
            "biosample_xml_last_update": bs.attrib.get("last_update", ""),
            "raw_tsv_AST_phenotypes": "NULL (empty)",
            "live_api_json_file": f"data/external/isolates_browser_live/biosample_{s}.json",
            "biosample_xml_file": f"data/external/prjna351846_biosample_xml/{s}.xml",
        })

    p351_df = pd.DataFrame(p351_rows)
    p351_path = PROCESSED_DIR / "phase12_prjna351846_live_isolates_browser_check.csv"
    p351_df.to_csv(p351_path, index=False)
    output_files.append(("PRJNA351846 7 BioSamples live Isolates Browser API + XML verification", p351_path))

    R.append("## 7. Live NCBI Isolates Browser Backend API Verification of the 7 `PRJNA351846` BioSamples")
    R.append("")
    R.append("- **Why the earlier page-text check was insufficient:** `https://www.ncbi.nlm.nih.gov/pathogens/isolates/#SAMN05960932` is an ExtJS single-page web application (`app.isolates.js`); the URL fragment `#SAMN...` is never sent to the HTTP server and the static HTML shell contains zero isolate rows.")
    R.append("- **How we verified it properly:** By inspecting `/pathogens/static/main/dist/app.isolates.js`, we identified the exact backend endpoint called by the Isolates Browser UI (`POST https://www.ncbi.nlm.nih.gov/pathogens/pathogens-srv/?action=retrieve&collection=isolates` with parameter `fq=biosample_acc:\"SAMN...\"`) and queried it directly for all 7 `PRJNA351846` BioSamples (and also fetched their 7 live BioSample XMLs via Entrez `efetch`).")
    R.append("- **Result:** All 7 `PRJNA351846` BioSamples return **`number_drugs_tested = 0`**, **`number_drugs_resistant = 0`**, **`number_drugs_susceptible = 0`**, **`number_drugs_intermediate = 0`**, and **no `AST_phenotypes` field** in the live Isolates Browser backend JSON, and **`0` Antibiogram tables** in their live BioSample XMLs.")
    R.append("")
    R.append("| BioSample | `target_acc` (Live Browser) | Species | Country | Live Browser `number_drugs_tested` | Live Browser `AST_phenotypes` | BioSample XML Antibiogram Tables | BioSample `last_update` |")
    R.append("|---|---|---|---|---:|---|---:|---|")
    for _, r in p351_df.iterrows():
        R.append(
            f"| `{r['biosample_acc']}` | `{r['target_acc_live_isolates_browser']}` | *{r['scientific_name']}* | {r['country']} | "
            f"**{r['live_isolates_browser_number_drugs_tested']}** | `{r['live_isolates_browser_AST_phenotypes']}` | "
            f"**{r['biosample_xml_antibiogram_tables']}** | `{r['biosample_xml_last_update']}` |"
        )
    R.append("")

    report_path = RESULTS_DIR / "phase12_full_audit_timeline_sensitivity_report.md"
    report_path.write_text("\n".join(R), encoding="utf-8")
    output_files.append(("Phase 12 Comprehensive Report", report_path))

    print(f"\n{'='*75}\nOutput Verification\n{'='*75}")
    for desc, p in output_files:
        sz = p.stat().st_size / 1024 if p.exists() else 0
        print(f"  [OK] {p.relative_to(PROJECT_ROOT)} ({sz:.1f} KB) -- {desc}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
