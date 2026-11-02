# Novelty search sheet — Africa AMR AST Audit manuscript
**Search date:** 2026-10-31 | **Analyst:** Mahee (3 parallel agents)

## Search log (supplement ke liye)
- **Europe PMC REST API** (`resultType=core`, `pageSize=25`, `FIRST_PDATE:[2020-01-01 TO 2026-12-31]`, preprints included), 5 queries, ~20–25 titles per query scanned, abstracts read for plausible hits; full text of PMC13513162 keyword-checked (Ctrl+F).
- **Web/Scholar-style** (`browser.search`), same 5 queries, top ~20 results each.
- **PubMed E-utilities** (`esearch`, `db=pubmed`, `reldate=2555` ≈ 7 years), same 5 queries.
- **Omani et al. 2026 preprint citations:** Europe PMC `GET /PPR/PPR1312056/citations` → hitCount 0 (koi citation nahi).

### 5 queries (exact)
1. `"Pathogen Detection" AND (AST OR "antimicrobial susceptibility") AND (metadata OR completeness OR availability)`
2. `("public genomes" OR "public repositories") AND "antimicrobial susceptibility" AND Africa AND phenotypic`
3. `BioSample AND antibiogram AND (discrepancy OR inconsistency OR "data quality")`
4. `"genotype-phenotype" AND "public data" AND Klebsiella AND Africa`
5. `"phenotypic data" AND genomes AND "data sharing" AND "antimicrobial resistance" AND Africa`

## Relevant papers

| # | Title | Year | Journal | Link | Ye kya karta hai (1 line) | Hamare kaam se overlap | Hamare kaam se farq |
|---|-------|------|---------|------|---------------------------|------------------------|---------------------|
| 1 | Antibiotic-Specific Genotype–Phenotype Concordance and Cross-Database Interoperability in Public Escherichia coli/Shigella WGS-AMR Metadata (Alshehri) | 2026 | Int J Mol Sci 27(16):7157 | https://pmc.ncbi.nlm.nih.gov/articles/PMC13513162/ | 539,918 NCBI PD E. coli/Shigella records par antibiotic-specific genotype-phenotype concordance (56,141 comparisons, 8 antibiotics) + BV-BRC interoperability | Direct: Section 3.5 (genotype-phenotype agreement) iska **confirmation** hai — cite karna lazmi | Full text verified: "Africa" 0 mentions (dataset 72% USA), "BioProject" 0 mentions; koi availability audit nahi, BioSample verification nahi ki (explicitly stated), inverted calls nahi |
| 2 | Surveillance Readiness Audit: Completeness of Surveillance-Critical Metadata in U.S. Clinical Pathogen Genomes, 2015 to 2026 (Igbuan) | 2026 | Preprints.org (preprint, posted 29 Oct 2026) | https://doi.org/10.20944/preprints202610.3005.v1 | 107 PD organism groups ke 1,239,575 US isolates mein 6 surveillance-critical metadata fields ki completeness, including AST availability (**0.8% ke paas AST**) | Sab se qareebi prior work: same resource (PD), same AST-availability sawal, same audit framing — cite karna lazmi | **US-only** (Africa: 0 mentions, first-hand check 31 Oct); brand-new preprint (not peer-reviewed); BioProject sirf submitter-type stratification mein (concentration analysis nahi); publication linkage nahi (0); BioSample sirf metadata source ke tor par (antibiogram verification nahi); release/snapshot versioning hai (annual Zenodo versions, Isolates Browser se named-isolate verification — hamare 23 Oct wale approach jaisa) |
| 3 | A comprehensive AMR genotype-phenotype database — CABBAGE (Dickens et al.) | 2026 | Nucleic Acids Res | https://pmc.ncbi.nlm.nih.gov/articles/PMC13501133/ | Curated AMR genotype-phenotype pairs ka public database (WHO priority pathogens) | Complementary resource — Discussion mein citable ("curated genotype-phenotype data kahan milta hai") | Database banata hai, audit nahi karta; availability/concentration/linkage nahi |
| 4 | Monitoring antimicrobial resistance trends from global genomics data: amr.watch (David et al.) | 2025 | PLOS Glob Public Health | https://pmc.ncbi.nlm.nih.gov/articles/PMC12643278/ | Public genomics data par global AMR trends dashboard | Sirf broad domain overlap | Trends tool hai, global scope; AST-availability audit nahi, Africa-specific nahi |
| 5 | Ciprofloxacin resistance in Klebsiella pneumoniae: phenotype prediction from genotype and global distribution of resistance determinants (Tsang et al.) | 2025 | bioRxiv (preprint) | https://doi.org/10.1101/2025.09.24.678318 | Kp mein ciprofloxacin phenotype ki genotype se prediction, globally | Genotype-phenotype theme (3.5 ka distant comparator) | Single drug-organism prediction study; repository availability audit nahi; Africa-specific availability nahi |
| 6 | Ten simple rules for the sharing of bacterial genotype-phenotype data on AMR (Chindelevitch et al.) | 2023 | PLoS Comput Biol 19(6):e1011129 | https://doi.org/10.1371/journal.pcbi.1011129 | Bacterial genotype-phenotype AMR data sharing ke 10 rules (per-isolate accessions, raw MICs) | Hamari recommendations se milta hai — Discussion mein cite karo | Methods paper hai, audit nahi |
| 7 | SeqAfrica: empowering Africa's fight against antimicrobial resistance through genomics (Nilsson/Hendriksen et al.) | 2025 | Front Public Health | https://doi.org/10.3389/fpubh.2025.1716498 | Fleming Fund SeqAfrica network: 29,269 pathogen genomes, 21 African countries; 2019 mein sirf 14 African countries GLASS ko phenotypic data de rahe thay | Background/context: Africa mein AMR data gaps | Capacity-building paper hai, repository audit nahi |
| 8 | Genomic diversity and antimicrobial resistance of Vibrio cholerae isolates from Africa (Foster-Nyarko et al.) | 2025 | Microb Genom | https://researchonline.lshtm.ac.uk/id/eprint/4679143/1/ | 4 African countries ke V. cholerae WGS; limitation: phenotypic AST ki kami se clinical implications assess na ho sakin | Motivation support: public African genomes mein phenotypic AST ki kami recognized problem hai | Single-organism surveillance study, audit nahi |
| 9 | Antimicrobial resistance genomics across Africa: critical determinants, repository bias and regional coordination (Omani et al.) | 2026 | medRxiv (preprint, PPR1312056) | https://doi.org/10.64898/2026.08.31.26361859 | 86,829 African BioSamples ka PD mein analysis: geographic/project concentration, repository bias | Pehle se cited (Introduction); 0 citations abhi tak — is par koi follow-on kaam nahi hua | Genotypic focus; AST availability audit nahi |
| 10 | ONT WGS vs phenotypic AST in 1,490 Salmonella, Taiwan (Hong et al.) | 2026 | Microbiol Spectr | (Query 3 se) | Genotype-phenotype discordance ki 4 categories | 3.5 ka comparator ho sakta hai | PD/BioSample metadata discrepancy par kuch nahi |

## Key negative results (novelty ko support karte hain)
- **BioSample antibiogram data-quality / systematic S-R inversion par koi paper nahi mila** (Query 3: PubMed 0 hits; web par kuch nahi) → PRJNA1322038 inverted-calls finding novel lagti hai.
- **Africa-focused AST-availability audit kahin nahi mili** (Query 2, 4, 5) → 0.93% wala main result novel lagta hai.
- **BioProject-level concentration ya BioProject↔publication linkage review kahin nahi mili.**

## Verified citable facts (user ke head-start se)
- **NCBI PD FAQ** (https://www.ncbi.nlm.nih.gov/pathogens/faq/): (a) *"Pathogen Detection accessions are not archival... because of the rapid real-time reanalysis"* — CONFIRMED; (b) *"The AST_phenotypes column corresponds to the antibiogram submission into BioSample database... Only isolates that have an antibiogram submitted will show AST data"* — CONFIRMED.
- **Chindelevitch 2023** DOI 10.1371/journal.pcbi.1011129 — CONFIRMED (PMID 37347768, PMCID PMC10286994).
- **Alshehri 2026 prespecified mapping rules** ("No antibiotic-specific rule was modified after inspecting genotype–phenotype performance") — hamare principled ESBL-definition approach ko support karta hai; Methods/Discussion mein citable.

## FAISLA: (B) partial overlap
- **Cite karo:** Alshehri 2026 (Section 3.5 = confirmation), Igbuan 2026 preprint (qareebi availability audit — US-only farq ke saath).
- **Discussion mein cite karo:** CABBAGE (complementary resource), Chindelevitch 2023 (recommendations), SeqAfrica 2025 + Foster-Nyarko 2025 (Africa data-gap motivation), PD FAQ (snapshot versioning + AST source).
- **Introduction ka aakhri paragraph rewrite:** "we did not find an earlier study…" ki jagah prior work ko global E. coli/Shigella concordance (Alshehri 2026) + US metadata-completeness audit (Igbuan 2026 preprint) ke tor par position karo; distinct contributions: Africa focus, project-level availability/concentration, publication linkage, BioSample verification, release-specific inversion.
- **(C) nahi:** angle badalne ki zaroorat nahi — combination (Africa + availability + concentration + linkage + verification + inverted calls) kahin nahi mili.

## Suggested replacement paragraph (Introduction, last paragraph) — draft
> Two recent studies frame the present work. Alshehri (2026) measured antibiotic-specific genotype–phenotype concordance across 539,918 public E. coli/Shigella records in NCBI Pathogen Detection, establishing large-scale concordance for eight antibiotics, but without geographic stratification (72% of eligible records were from the United States) and without validating AST calls against BioSample antibiograms. Igbuan (2026, preprint) audited surveillance-critical metadata completeness, including AST availability (0.8% of 1.2 million isolates), across 107 Pathogen Detection organism groups for U.S. clinical genomes. Neither study examined Africa specifically, quantified AST concentration across BioProjects, linked BioProjects to their publications, or verified repository calls against submitted antibiograms. Here we audit phenotypic AST availability, concentration, publication linkage, and call accuracy for African E. coli/Shigella and Klebsiella genomes in the October 2026 Pathogen Detection releases.
