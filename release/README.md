# Clean Release Package — Africa AMR Surveillance & Phenotypic AST Audit

This `release/` directory contains the self-contained, verified final outputs for the manuscript:

## 1. `release/tables/`
- `table1_ast_availability.csv`: Manuscript Table 1 (African AST availability + Rest-of-World & Global comparators with Wilson 95% CIs).
- `table1_global_rest_of_world_comparator.csv`: Detailed breakdown of Africa, Rest of World (Non-Africa and Uncertain/Missing location split and pooled), and Global AST availability across *E. coli/Shigella* ($N=588,600$), *Klebsiella* ($N=177,232$), and Combined ($N=765,832$).
- `table2_top5_countries.csv`: Manuscript Table 2 (Top 5 African countries by total genomic records).
- `table3_bioproject_literature_linkage.csv`: Manuscript Table 3 (13 reviewed BioProjects literature-to-NCBI linkage audit).
- `supp_table1_ast_availability_24aug.csv` & `supp_table2_top5_countries_24aug.csv`: Supplementary $\le 24$ August 2026 cutoff tables.
- `summary.csv`, `country_coverage.csv`, `top_bioprojects.csv`, `ecoli_shigella_split.csv`, `klebsiella_groups.csv`: Foundational main tables.

## 2. `release/figures/`
- `Figure1_country_total_vs_ast.(png|svg)` & `Figure1_caption.txt`
- `Figure2_cumulative_ast_share_by_project.(png|svg)` & `Figure2_caption.txt`
- `Figure3_bioproject_2d_linkage_matrix.(png|svg)` & `Figure3_caption.txt`
- `Figure4_prjna1322038_correction_and_gp_agreement.(png|svg)` & `Figure4_caption.txt`
- `all_figure_captions.md`: Combined standalone captions.
- `figures_1_to_4_plotted_numbers_source_table.csv`: Every single plotted number across Figures 1–4 traced to its exact `source_csv` and row selector.

## 3. `release/ledger_and_verification/`
- `manuscript_numbers_check.csv`: All 57 manuscript claims across Abstract, Methods, Results 3.1–3.5, Discussion, Tables 1–3, and Figures 1–4 dynamically recomputed from `source_csv` + `filter_expression` (100% `EXACT_MATCH`).
- `numbers_ledger.csv`: 90 verified headline metrics with programmatic `PASS` assertions.
- `phase16_mc038_mc043_audit_and_retraction.csv`: Formal retraction of Phase 15 markdown prose fabrications (`MC038`, `MC039`, `MC042`, `MC043` and the Carbapenemase 'zero change' claim).
- `phase16_carbapenemase_11_changed_isolates.csv` & `phase16_meropenem_carbapenem_old_vs_new_gp.csv`: Exact 11 isolates (`blaOXA-204` [$n=9$] and `blaOXA-244` [$n=2$]) and side-by-side Old (Phase 7/8) vs. New (`ReferenceGeneCatalog.txt` `subclass == CARBAPENEM`) 2x2 tables with Wilson 95% CIs.
- `phase16_klebsiella_43_discordant_meropenem.csv` & `phase16_klebsiella_43_discordant_summary.csv`: Isolate-level list and gene-family + MIC distribution for all 43 *Klebsiella* Meropenem `S/I` + carbapenemase-positive discordant isolates (`21 OXA-48-like only [excl. OXA-204]`, `8 OXA-204 only`, `12 NDM only`, `1 OXA-48-like + NDM`, `1 VIM only`).
- `final_ast_analysis_dataset_319_records.csv` & `final_ast_analysis_dataset_319_long.csv`: Canonical BioSample XML-corrected AST datasets.

## 4. Historical Working Notes (`docs/working_notes/`)
- Phase 2–13 intermediate `.md` reports are archived in `docs/working_notes/` with an explicit `SUPERSEDED STATEMENTS — HISTORICAL WORKING NOTE` header at the top of each file.
