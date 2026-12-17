CKM guideline trials: site geography and measured representation

Run
- Rscript CODE-01-analysis.R   (base R only, no packages; tested with R 4.5.3)
- Writes RESULTS-01 to RESULTS-04, then checks the published values and stops if any differs.

Data
- DATA-01-trials.csv: 1 row per trial (139). Site geography (registry and analysis classifications), lead country (parent organization; named legal entity for the sensitivity analysis), Puerto Rico site, guideline domain, enrollment, start year, sponsor class, US sites, registry location records, baseline age (mean, or median if no mean), whether race and sex were usable in the registry.
- DATA-02-group-counts.csv: 1 row per trial and group (401). count = participants in the group. denominator = group plus White (Asian, Black, AI/AN); Hispanic plus non-Hispanic (Hispanic/Latinx); female plus male (Female). source = registry (ClinicalTrials.gov, queried September 5, 2026) or publication (DOI given; used only when registry race data were unusable).
- DATA-03-benchmarks.csv: population shares with standard errors. NHANES 2011-2018, adults aged 20+ with CKM stage 2 or higher (Asian, Black, Hispanic/Latinx, Female); ACS 2012-2016, adults aged 20+ (AI/AN). Also CKM stage 2+ prevalence.

Code
- CODE-01-analysis.R: logit random-effects meta-analysis and meta-regression (Paule-Mandel, Knapp-Hartung), Holm correction over 33 tests.

Results (written by CODE-01)
- RESULTS-01-table.csv: Table.
- RESULTS-02-ppr.csv: participation-to-prevalence ratios by group and geography (Figure, A); intervals widened for NHANES sampling error; multinational share of pooled weight.
- RESULTS-03-odds-ratios.csv: 33 odds ratios with Holm-adjusted P values: US-only vs multinational (Figure, B) and 4 sensitivity models, age-adjusted, US-led vs non-US-led.
- RESULTS-04-other-values.csv: other counts and estimates reported in the letter, Supplement 1 and the response to reviewers.

Notes
- 139 trials: 61 US-only and 78 multinational by registry; 60 and 79 for analysis after NCT01985360 was reclassified (its publication documents enrollment outside the US).
- Publication counts: NCT02554890 uses the 2 arm counts (158 + 158 Black), not their repeated aggregate; NCT02346162 uses the overall counts for the 169-person analysis subset; NCT00017953 (Look AHEAD) uses the trial report, maps Native American to AI/AN and counts Asian or Pacific Islander as Asian; NCT03749746 excludes a mixed "Other (Asian, American Indian)" category; NCT02911337 keeps the reported count; NCT01724632 (mismatched report) and NCT02426138 (percentages only) contribute no publication counts.
- Screening counts upstream of the 139 trials are described in eMethods 1.
