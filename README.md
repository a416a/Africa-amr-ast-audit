# Africa AMR AST Audit (NCBI Pathogen Detection `PDG000000004.6359` and `PDG000000012.2549`)

Code and derived data for an audit of phenotypic antimicrobial susceptibility testing (AST) in **34,333 African *E. coli*/*Shigella* and *Klebsiella* records** in NCBI Pathogen Detection. The audit covers how many records have AST, which BioProjects supply it, whether linked papers hold AST that NCBI does not, whether the AST in the Pathogen Detection file matches the BioSample antibiogram, and how well resistance genes predict the phenotype.

## Reproducing the results

```bash
pip install -r requirements.txt
# 1. Download the two raw TSVs into data/raw/ (see data/README.md)
# 2. Run the pipeline
python run_all.py                 # scripts 01-18 from the raw TSVs
python run_all.py --from-filtered # scripts 03-18 (reuses the African subsets from 01-02)
python run_all.py --verify-only   # scripts 11-18 (XML audit, catalog audit, tables, figures 1-4, ledger, release, checksums)
```

The raw TSVs are not in the repository (~709 MB). The 319 BioSample XMLs used for the AST audit (`data/processed/biosample_xml/`) and the NCBI AMRFinderPlus Reference Gene Catalog (`data/external/amrfinderplus/ReferenceGeneCatalog.txt`, release `2026-08-07.1`) are committed in the repository, so the audit runs offline. All paths are relative to the repository root, and no script writes to `data/raw/`.

## Script order

| # | Script | What it does |
|:-:|---|---|
| 01 | `01_africa_metadata_filter.py` | Filters the raw TSVs to African records (23,090 *E. coli*/*Shigella* + 11,243 *Klebsiella*) |
| 02 | `02_validate_dates_and_geography.py` | Checks collection dates and country labels |
| 03 | `03_africa_detailed_analysis.py` | Species, country, and AMR gene summaries |
| 04 | `04_ast_deep_dive.py` | First pass over `AST_phenotypes` by BioProject |
| 05 | `05_dedup_and_reanalysis.py` | BioSample deduplication and overlap checks |
| 06 | `06_species_geography_ast_audit.py` | Species-level and country-level AST coverage |
| 07 | `07_species_snapshot_ast.py` | Compares the `<= 2026-08-24` cutoff with the full snapshot |
| 08 | `08_main_and_supplementary_tables.py` | Builds `data/processed/main_tables/` (also used for the 24-Aug tables) |
| 09 | `09_ast_genotype_phenotype.py` | Initial genotype–phenotype comparison (raw TSV calls, before correction) |
| 10 | `10_reconciliation_and_validation.py` | Cross-phase reconciliation checks |
| 11 | `11_phase7_rebuild_and_project_profiles.py` | BioProject profiles and literature linkage |
| 12 | `12_ast_audit_and_numbers_ledger.py` | AST BioProject audit; starts `numbers_ledger.csv` |
| 13 | `13_xml_audit_wilson_ci_and_ledger_tests.py` | BioSample XML audit of `PRJNA1322038`; Wilson 95% CIs |
| 14 | `14_full_xml_audit_timeline_sensitivity_and_ledger.py` | XML vs TSV for all 319 records; release timeline; I-as-R and CLSI/EUCAST sensitivity |
| 15 | `15_brinkac_timeline_esbl_sensitivity.py` | `PRJNA351846` / Brinkac 2019 check; descriptor vs FTP timestamps; ESBL Def a vs Def b |
| 16 | `16_manuscript_tables_figures_and_reproducibility.py` | Manuscript Tables 1–3, number check, figure data, ESBL allele list, 24-Aug tables, ledger, checksums |
| 17 | `17_catalog_esbl_carbapenemase_figures_and_manuscript_check.py` | AMRFinderPlus `ReferenceGeneCatalog.txt` (`v2026-08-07.1`) ESBL & carbapenemase allele audit, GP re-evaluation (Def c, a, b and Carb Def 0, 1, 2), and Figures 1–4 (300 dpi PNG + SVG + captions) |
| 18 | `18_phase16_reconciliation_global_comparator_and_release.py` | Dynamically evaluated `manuscript_numbers_check.csv` (54 claims, 0 post-hoc matching), forensic retraction of `MC038`–`MC043` & Carbapenemase zero-change claim (`phase16_mc038_mc043_audit_and_retraction.csv`), 11 changed `blaOXA-204`/`-244` isolates & Old vs New 2x2 tables, Figures 1–4 plotted numbers source table & PNG metadata stripping, Rest-of-World & Global comparator from raw TSVs (`table1_global_rest_of_world_comparator.csv`), `docs/working_notes/` archive, and clean `release/` folder |

## Main outputs

**Clean release package & working notes archive**
- `release/`: Self-contained release directory containing `release/tables/`, `release/figures/`, `release/ledger_and_verification/`, `release/README.md`, and `release/checksums.sha256`
- `docs/working_notes/`: Phase 2–13 intermediate `.md` reports archived with an explicit `SUPERSEDED STATEMENTS — HISTORICAL WORKING NOTE` header at the top of each file

**Manuscript tables** (`data/processed/manuscript_tables/`)
- `table1_ast_availability.csv`: 319/34,333 African records with AST (`0.93%` [Wilson 95% CI `0.83–1.04%`]); `79/23,090` *E. coli*/*Shigella* (`0.34%` [`0.27–0.43%`]); `240/11,243` *Klebsiella* (`2.13%` [`1.88–2.42%`]), plus Rest-of-World (Non-Africa and Uncertain/Missing location split and pooled) and Global comparators
- `table1_global_rest_of_world_comparator.csv`: Full breakdown across Africa, Rest of World — Non-Africa (`10,831/488,273` [`2.22%`] *E. coli*; `2,142/147,476` [`1.45%`] *Klebsiella*), Rest of World — Uncertain/Missing Location (`142/77,237` [`0.18%`] *E. coli*; `252/18,513` [`1.36%`] *Klebsiella*), Rest of World — Pooled (`10,973/565,510` [`1.94%`] *E. coli*; `2,394/165,989` [`1.44%`] *Klebsiella*), and Global (`11,052/588,600` [`1.88%`] *E. coli*; `2,634/177,232` [`1.49%`] *Klebsiella*)
- `table2_top5_countries.csv`: Malawi 7,252 (0 AST), Kenya 5,630 (7), South Africa 4,401 (16), Tanzania 2,394 (0), Nigeria 1,700 (64)
- `table3_bioproject_literature_linkage.csv`: the 13 BioProjects reviewed against the literature (4 with AST in NCBI, 9 without)
- `data/processed/manuscript_numbers_check.csv`: 54 claims across Abstract, Methods, Results 3.1–3.5, Tables 1–3, and Discussion, each dynamically recomputed from `source_csv` and `filter_expression` (`54/54 EXACT_MATCH`, including `8,519/23,090 [36.9%]` for the 5 largest *E. coli* BioProjects and `4,921/23,090 [21.3%]` for the 3 Malawian *E. coli* BioProjects directly from `top_bioprojects.csv`)

**Publication figures and captions** (`results/figures/`)
- `Figure1_country_total_vs_ast.png` (300 dpi, stripped binary chunks), `.svg`, `Figure1_caption.txt`: Country-wise total vs AST records
- `Figure2_cumulative_ast_share_by_project.png` (300 dpi, stripped binary chunks), `.svg`, `Figure2_caption.txt`: Cumulative AST share by BioProject
- `Figure3_bioproject_2d_linkage_matrix.png` (300 dpi, stripped binary chunks), `.svg`, `Figure3_caption.txt`: BioProject 2D linkage matrix
- `Figure4_prjna1322038_correction_and_gp_agreement.png` (300 dpi, stripped binary chunks), `.svg`, `Figure4_caption.txt`: `PRJNA1322038` before/after S↔R inversion and genotype-phenotype agreement (including Old Phase 7/8 vs New Catalog `CARBAPENEM` bars)
- `all_figure_captions.md`: Combined standalone captions for Figures 1–4
- `figures_1_to_4_plotted_numbers_source_table.csv` (also in `data/processed/figure_data/`): Every plotted number across Figures 1–4 (86 rows) traced to its exact `source_csv` and `row_selector`

**Figure data** (`data/processed/figure_data/`)
- (a) `fig_a_country_total_vs_ast.csv`: 47 country labels, total vs AST records (8 with any AST)
- (b) `fig_b_cumulative_ast_share_by_project.csv`: cumulative AST share by BioProject (E. coli, Klebsiella, combined)
- (c) `fig_c_project_2d_linkage_matrix.csv`, `fig_c_project_2d_linkage_counts.csv`: NCBI AST status × literature AST status
- (d) `fig_d_genotype_phenotype_before_after.csv`: sensitivity/specificity with Wilson CIs, before and after the BioSample correction
- (e) `fig_e_prjna1322038_inversion_before_after.csv`, `fig_e_prjna1322038_drug_level_before_after.csv`: `PRJNA1322038` calls, 3,126 of 3,282 inverted (2,210 S→R, 916 R→S; 156 I unchanged)

**AMRFinderPlus Reference Gene Catalog audits, forensic retractions & other outputs**
- `data/processed/esbl_allele_classification_list.csv`, `data/processed/phase15_esbl_catalog_allele_audit.csv`: Catalog `class`/`subclass` and ESBL status of every `blaCTX-M`/`blaSHV`/`blaTEM` token under Primary Catalog Definition (c), `blaCTX-M`-only Definition (a), and Legacy Definition (b)
- `data/processed/phase15_unmatched_catalog_tokens.csv`: Explicit list of family-level/partial tokens without an exact `allele` entry in `ReferenceGeneCatalog.txt`
- `data/processed/phase15_ceftriaxone_esbl_catalog_gp.csv`, `data/processed/phase15_esbl_def_c_vs_b_changes.csv`: Re-run of Ceftriaxone & 3GC vs ESBL across all definitions, projects, and `R` vs `R+I` groupings with Wilson 95% CIs
- `data/processed/phase15_carbapenemase_catalog_allele_audit.csv`, `data/processed/phase15_meropenem_carbapenem_catalog_gp.csv`: Allele-level audit of `KPC`, `NDM`, `VIM`, `IMP`, `OXA-48-like`, and porin point mutations with `subclass == CARBAPENEM`
- `data/processed/phase16_carbapenemase_11_changed_isolates.csv`, `data/processed/phase16_meropenem_carbapenem_old_vs_new_gp.csv`: Explicit list of all 11 isolates (`2 E. coli` with `blaOXA-244` and `9 Klebsiella` with `blaOXA-204`) whose carbapenemase status changed from Phase 7/8 to Catalog `CARBAPENEM`, and side-by-side Old vs New 2x2 tables with Wilson 95% CIs
- `data/processed/phase16_mc038_mc043_audit_and_retraction.csv`: Formal retraction of Phase 15 markdown prose fabrications (`MC038`, `MC039`, `MC042`, `MC043` and the Carbapenemase 'zero change' claim)
- `data/processed/prjna351846_93_records_geo_loc_name_breakdown.csv`: all 93 `PRJNA351846` records have `geo_loc_name = Nigeria`
- `data/processed/supplementary_24aug/`: tables restricted to `target_creation_date <= 2026-08-24` (32,147 records; 319 with AST)
- `data/processed/numbers_ledger.csv`: 85 audited numbers with source file, snapshot, data origin, and pre-correction-TSV dependency flag (`100% PASS`)
- `checksums.sha256`, `data/processed/sha256_checksums.csv`: SHA-256 for raw inputs and 50 tracked outputs
