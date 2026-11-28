# KEGG reaction orientations in the SBtab files of this folder (note of 2026-11-21)

The SBtab files listed below are kept unchanged as legacy versions (results, backups, published or archived versions).
Each of them got one comment line (`% Note (2026-11-21): ...`) after the `!!SBtab` line of each affected table; the data
were not changed.

**The problem.** In SBtab 1.1 and 1.2, a plain KEGG reaction ID (e.g. `R01015`) means that the reaction is written in
the orientation of the KEGG reaction; a reaction written the other way round must be annotated as
`["R01015","orientation-reversed"]` (column `!ReactionIdentifiers:kegg.reaction` in Reaction tables,
`!Reaction:Identifiers:kegg.reaction` in data tables). In these files, plain KEGG IDs are also given for reactions
written opposite to the KEGG reaction (e.g. triose-phosphate isomerase `TIM_R01015`, written as glycerone phosphate ->
glyceraldehyde 3-phosphate, while KEGG R01015 is glyceraldehyde 3-phosphate <=> glycerone phosphate). Data tables that
refer to such model reactions (column `!Reaction`) have plain KEGG IDs as well, while their values refer to the model
reaction.

**Consequences.** The values in the files are not wrong: they refer to the reactions as written in the model. But a
tool that matches data by KEGG reaction IDs and follows the SBtab specification would convert them wrongly (kcat+ <->
kcat-, Keq -> 1/Keq, dG -> -dG). In addition, results computed before 2026-11-21 from the BRENDA kinetic data
(`kinetic_constants_brenda*.tsv`, whose kcat labels were swapped until 2026-11-21) may contain forward and reverse kcat
values in the wrong places; see `~/models/biological-data/kinetic-data/README.md`.

**Current versions.** The active model files were updated on 2026-11-21 (`modeling-toolkit annotate --mode orientations`);
the Matlab function `kinetic_data_load` (Metabolic Network Toolbox) now converts data matched by KEGG IDs to the
orientation of the model reactions, using `mnt_reaction_kegg_orientation`. Log of the changes:
`~/projekte/sbtab/Claude/inventory/fix_2026-11-21/`.

## Files with the note (232)

Number of files per subfolder:

- `escherichia-coli_artificial/noisefree_state_no_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_no_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_no_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_Keq_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_Keq_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_Keq_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_kinetic_alpha_0.5_beta_1/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisefree_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_Keq_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_Keq_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_Keq_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisefree_state_noisy_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_no_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_no_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_no_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_Keq_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_Keq_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_Keq_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisefree_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_Keq_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_Keq_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_Keq_alpha_1_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_kinetic_alpha_0.5_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_kinetic_alpha_0_beta_0/data/`: 4
- `escherichia-coli_artificial/noisy_state_noisy_kinetic_alpha_1_beta_0/data/`: 4
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_balanced_alpha_1/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/no_kinetic_data_original_alpha_1/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_balanced_alpha_1/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/with_Keq_data_original_alpha_1/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_balanced_alpha_1/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_0.001/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_0.01/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_0.1/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_0.5/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_0/data/`: 3
- `escherichia-coli_noor_2016/with_kinetic_data_original_alpha_1/data/`: 3
