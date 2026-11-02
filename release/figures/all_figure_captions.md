# Standalone Figure Captions (Figures 1–4)

---

## Figure 1

Figure 1. Geographic distribution of public Escherichia coli/Shigella and Klebsiella genomes versus phenotypic antimicrobial susceptibility testing (AST) availability across Africa in NCBI Pathogen Detection (releases PDG000000004.6359 and PDG000000012.2549; N = 34,333 records across 47 African country/territory labels).
(A) Horizontal stacked bar chart of the 15 African countries with the largest number of genomic records (accounting for 31,319/34,333 [91.2%] of all African records), partitioned into E. coli/Shigella (blue; n = 23,090) and Klebsiella (vermilion; n = 11,243). Labels to the right of each bar report the combined total (E. coli + Klebsiella) and the exact AST numerator/denominator (AST records / total country records and percentage). High-volume countries such as Malawi (0/7,252; 0.00%) and Tanzania (0/2,394; 0.00%) have zero linked AST records.
(B) Horizontal stacked bar chart of all eight African countries that have at least one AST-populated record (total n = 319/34,333 [0.93%]: 79/23,090 [0.34%] E. coli and 240/11,243 [2.13%] Klebsiella). The remaining 39 of 47 African country labels (40/47 in E. coli/Shigella and 25/31 in Klebsiella) have zero AST records. Tunisia (99/319 [31.0%] of all AST; 99/737 [13.43%] of country records), Zambia (75/319 [23.5%]; 75/475 [15.79%]), and Nigeria (64/319 [20.1%]; 64/1,700 [3.76%]) together contribute 238/319 (74.6%) of all African AST records.

---

## Figure 2

Figure 2. Concentration of African phenotypic antimicrobial susceptibility testing (AST) records across contributing NCBI BioProjects (n = 319 AST-populated records across 11 unique BioProjects).
(A) E. coli/Shigella (6 AST-contributing BioProjects; n = 79 AST records): PRJNA1322038 alone contributes 47/79 (59.5%), the top two projects (PRJNA1322038 and PRJNA1242317) contribute 72/79 (91.1%), and the top three projects (adding PRJNA541983) contribute 74/79 (93.7%). Bracketed fractions [k/N] show within-BioProject AST completeness.
(B) Klebsiella (7 AST-contributing BioProjects; n = 240 AST records): PRJNA1160997 contributes 96/240 (40.0%), the top two projects (PRJNA1160997 and PRJNA1322038) contribute 176/240 (73.3%), and the top three projects (adding PRJNA1156689) contribute 220/240 (91.7%).
(C) Combined across both organism groups (11 unique BioProjects; n = 319 AST records): PRJNA1322038 (127/319; 39.8%), PRJNA1160997 (96/319; 30.1%), and PRJNA1156689 (46/319; 14.4% [46/115 within project]) together supply 269/319 (84.3%) of all African AST records, and the top four projects (adding PRJNA1242317, 25/319 [7.8%]) supply 294/319 (92.2%).

---

## Figure 3

Figure 3. Two-dimensional classification matrix comparing phenotypic antimicrobial susceptibility testing (AST) availability in NCBI Pathogen Detection against AST reporting in linked peer-reviewed publications and preprints across 13 purposively reviewed African BioProjects (total N = 12,082 isolate records; 294/12,082 with AST in NCBI).
Rows stratify BioProjects by NCBI AST completeness: Yes (100% in NCBI; 3/13 BioProjects: PRJNA1322038 [127/127], PRJNA1160997 [96/96], PRJNA1242317 [25/25]), Partial (40.0% in NCBI; 1/13 BioProject: PRJNA1156689 [46/115]), and No (0% in NCBI; 9/13 BioProjects: 0/11,719 records, including PRJEB65965 = 866 E. coli + 708 Klebsiella = 1,574 records). Columns stratify projects into seven literature linkage categories, distinguishing PRJEB37378 ('No per-isolate AST (ESBL screening only)'; 0/4,054 AST in NCBI) from PRJNA1274034 ('Genomic paper without phenotypic AST'; 0/423 AST in NCBI). Each cell displays the number of BioProjects (n/13), the pooled AST numerator/denominator (AST records / total isolate records in cell), and the per-BioProject AST fraction. Among the 9 BioProjects with 0 AST in NCBI, only one (PRJNA351846, Nigeria; 0/93 AST in NCBI) published per-isolate MICs in its paper (Brinkac et al., 2019; 7/93 isolates).

---

## Figure 4

Figure 4. Impact of the PRJNA1322038 S/R call inversion in the October 2026 NCBI Pathogen Detection metadata TSVs and the NCBI AMRFinderPlus Reference Gene Catalog (v2026-08-07.1) allele classification on genotype-phenotype agreement.
(A) Stacked bar chart of categorical AST calls (Resistant [R, vermilion], Intermediate [I, orange], Susceptible [S, blue]) for PRJNA1322038 (n = 127 isolates: 47 E. coli [1,216 drug calls] and 80 Klebsiella [2,066 drug calls]; 3,282 total drug calls) before correction (raw Pathogen Detection TSV) and after correction (BioSample XML antibiogram ground truth). Across PRJNA1322038, 3,126/3,282 (95.2%) drug calls were inverted between S and R (2,210 S->R and 916 R->S), while all 156/3,282 (4.8%) I calls were unchanged.
(B) Sensitivity (bluish-green bars) and specificity (blue bars) with Wilson 95% confidence intervals (error bars and bracketed ranges) across all tested African AST isolates (All_Projects). Correcting the PRJNA1322038 TSV inversion restores ceftriaxone-ESBL specificity from 8.5% (4/47; 95% CI 3.4-19.9%) to 100.0% (6/6; 61.0-100.0%) in E. coli (n = 52) and from 14.8% (12/81; 8.7-24.1%) to 76.9% (10/13; 49.7-91.8%) under legacy Definition (b) or 100.0% (13/13; 77.2-100.0%) under Reference Gene Catalog Definition (c) and blaCTX-M-only Definition (a) in Klebsiella (n = 131). For meropenem versus carbapenemase genes in E. coli (n = 53, R vs. S+I), sensitivity is 75.0% (6/8; 40.9-92.9%) and specificity is 95.6% (43/45; 85.2-98.8%) under the Phase 7/8 pattern list or 93.3% (42/45; 82.1-97.7%) under ReferenceGeneCatalog subclass = CARBAPENEM (which adds blaOXA-244 in SAMN51434485). In Klebsiella (n = 240), sensitivity is 95.3% (102/107; 89.5-98.0%) and specificity is 73.7% (98/133; 65.6-80.4%) under R vs. S+I (83.8% [98/117; 76.0-89.4%] under R+I vs. S) with the Phase 7/8 pattern list, compared with sensitivity 96.3% (103/107; 90.8-98.5%) and specificity 67.7% (90/133; 59.3-75.0%) under R vs. S+I (sensitivity 96.7% [119/123; 91.9-98.7%] and specificity 76.9% [90/117; 68.5-83.6%] under R+I vs. S) when the 9 blaOXA-204 isolates in PRJNA1160997 (1 meropenem-R [>32 mg/L] and 8 meropenem-S with MICs 0.25-2 mg/L) are included via ReferenceGeneCatalog subclass = CARBAPENEM.
