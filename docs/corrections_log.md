# corrections_log.md

Corrections made during the project. Dates are approximate (edit them).

| # | Date | What was wrong | Correct value / action | Effect |
|---|------|----------------|------------------------|--------|
| 1 | ~21 Oct | Phase 7 summary listed PRJEB98550, PRJNA508509, PRJNA1274034, PRJNA962904, PRJNA351846 as AST-contributing projects | Raw recount: these have 0 AST. AST comes from 11 other BioProjects | Cause: country AST counts paired with wrong accessions in a manual summary. CSV counts were not affected |
| 2 | ~21-23 Oct | Conflicting Shigella AST counts (48/31 vs 79/0) | Shigella 0/1,145; all 79 AST records are E. coli | None after reconciliation |
| 3 | ~23 Oct | Genotype-phenotype results (Phases 7-9) looked implausible | Cause: S/R calls inverted for PRJNA1322038 in releases PDG000000004.6359 and PDG000000012.2549 (BioSample corrected on 13 Oct 2026). AST content now taken from BioSample XML | All genotype-phenotype numbers recomputed |
| 4 | ~24 Oct | "9 Oct snapshot ... 4 days later" | Metadata published by NCBI on 12 Oct 10:21 UTC (Klebsiella) and 13 Oct 02:14 UTC (E. coli); BioSample update 13 Oct 14:55-14:56 UTC | Wording corrected |
| 5 | ~24 Oct | SAMN51434876 ceftriaxone MIC written as 8 mg/L in prose | XML: >64 mg/L; country Tunisia | Prose typo |
| 6 | ~28-29 Oct | PRJNA351846 countries "55 Nigeria, 21 South Africa, 17 Cote d'Ivoire"; AST method "Vitek-2" | All 93 records are Nigeria; Brinkac et al. used Etest [confirm in paper] | Prose corrected |
| 7 | ~29 Oct | ESBL definition (b) counted all numbered blaSHV/blaTEM except SHV-1, SHV-11, TEM-1 | Changed to AMRFinderPlus catalog subclass (CEPHALOSPORIN) after seeing results; (a) CTX-M only and (b) legacy kept as sensitivity | Klebsiella ceftriaxone specificity 76.9% -> 100% |
| 8 | ~31 Oct | Number-check items MC038, MC039, MC042, MC043 (Kenya 4,619; Morocco 1,899; Mali 1,047; 4,921 missing years) | Not in any CSV; retracted. Correct sources: top_bioprojects.csv (8,519 and 4,921) | Check rebuilt with formula and source for each claim |
| 9 | ~31 Oct | Carbapenemase list omitted blaOXA-204 (n=9) and blaOXA-244 (n=2) | Catalog subclass CARBAPENEM list used; 11 isolates changed | Klebsiella meropenem specificity 73.7% -> 67.7%; discordant isolates 35 -> 43 |
| 10 | ~1-2 Nov | Draft: 63.8%; "16 with MIC 4-8 mg/L"; Fig 1A header 31,797; Fig 3 title 11,619 | 63.7%; 15 with MIC 4-8 (16 intermediate); 31,319; 11,719 | Text and figures corrected |
| 11 | ~2 Nov | Independent Africa filter gave 23,075 E. coli records | 15 records labelled "Swaziland" (Eswatini) in the raw file; pipeline counts them | 23,090 confirmed |

Lesson: AI-generated summaries contained errors. Every reported number is traced to a CSV in numbers_ledger.csv and manuscript_numbers_check.csv.

Freeze: 5 Nov 2026 — numbers frozen at freeze v1.0. Verified 6 Nov 2026 (python run_all.py --verify-only): manuscript_numbers_check.csv 57/57 EXACT_MATCH; numbers_ledger.csv 90 rows PASS.
