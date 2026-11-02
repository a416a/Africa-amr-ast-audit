# decisions.md — Audit trail of key methodological decisions

Project: Africa AMR AST Audit (NCBI Pathogen Detection, Oct 2026 snapshots).
Maintained by the author; entries are dated. Superseded decisions are kept
below with their retraction note — nothing is silently rewritten.

## 2026-10-21 — ESBL allele definition (principled, pre-specified)

ESBL status of each AMR genotype allele is defined by the **NCBI Reference
Gene Catalog** (the same source AMRFinderPlus itself uses), version
`2026-08-07.1` (`data/external/amrfinderplus/ReferenceGeneCatalog.txt`):
an allele counts as ESBL iff its catalog `product_name` contains
"extended-spectrum" (e.g. blaCTX-M-15, blaSHV-12, blaSHV-2A).
**blaSHV-28 is NOT ESBL** (catalog: "broad-spectrum class A beta-lactamase",
subclass BETA-LACTAM). The definition was fixed before inspecting
genotype-phenotype performance. The older broad rule ("numbered blaSHV
except SHV-1/11") is kept only as a sensitivity analysis.

## 2026-10-21 — Literature linkage categories (exactly 5)

Each reviewed BioProject gets one of: `no_phenotypic_ast`, `summary_only`,
`no_paper`, `prepub`, `paper_ast_not_in_ncbi`.

## 2026-10-23 — PRJNA1322038 inverted S<->R calls

The PD snapshot `PDG000000004.6359` (published 2026-10-13) carries S<->R
inverted AST_phenotypes for PRJNA1322038 (95.2% of 3,282 isolate-drug calls;
verified against the live NCBI Isolates Browser and BioSample pages on
2026-10-23/24, which agree with each other). Decision: all PRJNA1322038 AST
values used in the analysis come from **current BioSample XML** (post
2026-10-13 correction), not from the inverted TSV snapshot. The inversion
is reported as a finding, with the snapshot version stated.

## 2026-11-02 — Carbapenemase definition (catalog re-run, Phase 16)

Carbapenemase = catalog `subclass == CARBAPENEM`. This includes the OXA-48-like
alleles **blaOXA-204** (n=9 Klebsiella, PRJNA1160997, Tunisia) and
**blaOXA-244** (n=2 E. coli); 11 isolates changed gene status False -> True
vs the legacy pattern list. The Phase 15 "zero change" claim was caused by a
bug (`blaOXA-204`/`-244` mistakenly inside `is_carb_legacy`) and is retracted
(see corrections_log.md).

## 2026-11-02 — Geographic comparator

Rest-of-world is split into **Non-Africa** and **Uncertain/Missing location**
(shown separately and pooled), because 77,237 E. coli records (13.1%) lack a
usable location label — a data-quality finding in its own right.

## 2026-11-02 — Repository scope (private first)

Repo goes public only after: the 63.75% fix, the ESBL catalog-rule re-run,
the independent numbers check, and a final LICENSE decision. Raw 550 MB TSVs
are never committed (GitHub 100 MB limit); download via NCBI FTP, see
data/README.md. The manuscript draft itself stays out of the repo until
publication.
