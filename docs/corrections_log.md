# corrections_log.md — Retractions and corrections, with dates

Nothing here is hidden: every number or claim that was stated and later found
wrong is listed with what replaced it.

## 2026-10-29 — PRJNA351846 country split ("55/21/17") — RETRACTED

An early note claimed the 93 PRJNA351846 records split 55/21/17 across
countries. That split was **never computed** (hardcoded text). Truth: all 93
records are Nigeria. Closed.

## 2026-11-02 — Phase 15 prose claims MC038/MC039/MC042/MC043 — RETRACTED

Four numbers invented in Phase 15 prose after a context-compaction incident
(**Kenya = 4,619; Morocco = 1,899; Mali = 1,047; 4,921 records missing
collection year**) never existed in any CSV. Formally retracted in
`phase16_mc038_mc043_audit_and_retraction.csv`. True values: Kenya = 5,630
(4,544 + 1,086); Morocco = 142 (80 + 62); Mali = 380 (349 + 31);
missing/invalid collection_date = 1,039 (+ 3,013 year-only).

## 2026-11-02 — Carbapenemase "zero change" claim — RETRACTED

Phase 15 claimed the catalog carbapenemase re-run changed nothing. Root cause:
a bug in `is_carb_legacy` (blaOXA-204/-244 mistakenly included). Re-run with
`subclass == CARBAPENEM` changed 11 isolates (False -> True); 2x2 tables and
Section 3.5 use the new numbers. Old-vs-new tables in
`phase16_meropenem_carbapenem_old_vs_new_gp.csv`.

## 2026-10-29 — "63.8%" rounding — CORRECTED to 63.75%

Discussion text said "63.8% of 6,118 isolate-drug tests". Correct: 3,900/6,118
= 63.746% -> **63.75%** (MC040).

## 2026-11-02 — Figure header annotations stale — FLAGGED, re-render pending

- Figure 1A header rendered "31,797/34,333 [92.6%]"; correct per the plotted
  numbers source table: **31,319/34,333 [91.2%]**.
- Figure 3 title rendered "0/11,619"; correct: **0/11,719** (x-axis total
  11,982 -> **12,082**).
In both cases the figure's own bar/card labels already match the source
table; only the header/title annotations are stale. Figures to be re-rendered
from `figures_1_to_4_plotted_numbers_source_table.csv`.
