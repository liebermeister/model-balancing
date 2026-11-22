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
