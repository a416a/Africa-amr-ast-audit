# decisions.md

| Topic | Decision | Reason |
|-------|----------|--------|
| Data | NCBI Pathogen Detection PDG000000004.6359 (E. coli/Shigella) and PDG000000012.2549 (Klebsiella); metadata only | Public, versioned; raw SHA-256 recorded |
| Freeze date | 5 Nov 2026 | After this only ledger-verified numbers |
| Africa definition | 55 AU member states + Reunion and Mayotte (territories); "Swaziland" = Eswatini | Free-text geo_loc_name; manual audit of confusable labels |
| AST availability | AST_phenotypes not empty / number_drugs_tested > 0 | NCBI FAQ: reflects antibiogram submitted to BioSample |
| AST content | BioSample XML (fetched 23 Oct 2026) is the reference; TSV call kept as tsv_call | Inverted calls in one project in these releases |
| ESBL genes | AMRFinderPlus catalog subclass CEPHALOSPORIN (release 2026-08-07.1) | Principled external source; changed after seeing results (see corrections log #7) |
| Carbapenemase genes | Catalog subclass CARBAPENEM (acquired alleles), incl. OXA-204 and OXA-244 | Earlier list incomplete (corrections log #9) |
| Intermediate (I) | Non-resistant in main analysis; resistant as sensitivity analysis | Standards differ (EUCAST vs CLSI) |
| Literature review | 13 BioProjects (5 largest, 4 additional, 4 largest AST projects); purposive | Time limit; stated as limitation |
| Target outlet | AWB Journal not chosen (no ISSN, DOAJ or published articles found); preprint after mentor feedback, then a journal | Journal checks 21 Oct 2026 |
| Authorship | First author: Muhammad Azeem. Mentor role to be agreed | Discuss with professor |
| AI use | Declared in the manuscript | Scripts by an AI coding assistant; planning and drafting with an AI assistant; all numbers checked by the author 
