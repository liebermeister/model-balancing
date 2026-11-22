Balanced kinetic parameters for the E. coli model
=================================================

Balancing results from the script `mb_e_coli_balance_parameters.m` (not included in this repository).

The file `escherichia-coli_balanced_parameters.tsv` is also used in the article.

The files `escherichia-coli_balanced_parameters_fig_1.pdf` and `escherichia-coli_balanced_parameters_fig_2.pdf` show graphics of the balancing results.

## Recomputed 2026-11-22

The balanced set was recomputed on 2026-11-22 from corrected kinetic data: in `escherichia-coli_noor_2016_kinetic_data_modified.tsv`,
six BRENDA kcat values were in the wrong direction (old label swap in the BRENDA table of Bar-Even 2011; ICD, PDH, ZWF, PGD, TIM
removed, TAL moved to the reverse direction). The prior table is the one with which the set was made on
2021-04-17 (`mb_prior_2021-04-17.tsv`, link in this folder; the default prior of the model balancing package has changed since).
Changes are mostly in these six reactions (e.g. TIM kcat+ 1604 -> 28 1/s, PDH kcat- 0.08 -> 9.4 1/s, ZWF kcat- 334 -> 14 1/s).
The values in the article are the old ones. Old files: `INCORRECT-OLD-VERSIONS/`.

## Recomputed again 2026-11-22 (TIM, geometric mean)

Recomputed after two further changes: the TIM reverse kcat (GAP -> DHAP) 4500 1/s was added to the kinetic data as a
second value besides 250 1/s (see `~/models/biological-data/kinetic-data/literature-values/README.md`), and mnt
`kinetic_data_load` now combines repeated data values by their geometric mean (here: 1061 1/s for the TIM reverse kcat).
Only the TIM values changed (kcat+ 27.7 -> 113.8 1/s, kcat- 252 -> 1055 1/s); all other values are unchanged.
Previous files: `INCORRECT-OLD-VERSIONS/*_INCORRECT-OLD-VERSION_2026-11-22b.*` (and `*_2026-11-22.*`, the 2021 version).
The model balancing results in `~/matlab/projects/model_balancing/results/` (recomputed 2026-11-22) were made with the
previous set and the previous kinetic data.

## Recomputed a third time 2026-11-22 (TIM: E. coli values)

The TIM kcat values of the kinetic data were replaced by E. coli literature values (product kcat GAP -> DHAP
4500 -> 9000 1/s; substrate kcat DHAP -> GAP 150 1/s; second product kcat 250 1/s unchanged; see
`~/models/biological-data/kinetic-data/literature-values/README.md`). Only TIM changed (kcat+ 113.8 -> 151.9 1/s,
kcat- 1055 -> 1469 1/s; all other values within 1.5%). Previous files: `INCORRECT-OLD-VERSIONS/*_2026-11-22c.*`.
