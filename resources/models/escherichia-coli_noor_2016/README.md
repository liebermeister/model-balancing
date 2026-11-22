Example model: E. coli central metabolism
=========================================

Model of E. coli central metabolism from Noor et al. (2016) (see `../README.md` for the reference).

Files defining the model structure:

* `escherichia-coli_noor_2016.xml`: SBML file (network structure)

* `escherichia-coli_noor_2016.tsv`: SBtab file (network structure)

* `escherichia-coli_noor_2016_ConcentrationConstraint.tsv`: SBtab file (metabolite concentration constraints)

* `escherichia-coli_noor_2016_Position.tsv`: SBtab file (layout information for network graphics)

Data files:

* `escherichia-coli_ccm_kinetic_data`: kinetic data (see the README file in that folder)

* `escherichia-coli_ccm_state_data_COPY_FOR_INFO.tsv`: metabolic state data (copy, for information)

* `escherichia-coli_example_reference_state.mat`: reference state for the E. coli model, determined by enzyme cost minimization
  and written by `matlab/mb_escherichia_coli_c_init.m`. It is only used for the E. coli test model with artificial data,
  as a starting point for generating realistic artificial data.

* `mat-files`: model and data from the enzyme cost minimization toolbox (see the README file in that folder)

Other information

* The matlab script for computing the reference state can be found in the subfolder `matlab`

For running model balancing on this example, please see the demo scripts
`demo_mb_artificial_data.m` and `demo_mb_experimental_data.m` in the folder `model-balancing/demo`
(in the main directory of this repository).

## Provenance

* `escherichia-coli_noor_2016.xml`: from the enzyme cost minimization example model for E. coli
  (original filename `ecoli_ccm_ProteinComposition_Network.xml`).
  Note: the information about external metabolites (boundaryCondition=True) in this file is wrong and needs to be fixed.

* `escherichia-coli_noor_2016.tsv`: from the Metabolic Network Toolbox (parameter balancing models, `mnt_parameter_balancing/models`);
  modified: oxaloacetate set to internal.

* `escherichia-coli_ccm_state_data_COPY_FOR_INFO.tsv`: state data used in model balancing runs for this model
  (results folder `escherichia-coli_noor_2016/no_kinetic_data_balanced`).


## Provenance (reconstructed 2026-11-14)

* Kinetic data `escherichia-coli_ccm_kinetic_data/escherichia-coli_noor_2016_kinetic_data_modified.tsv`: identical to
  `e_coli_noor_2016_kinetic_data_modified.tsv` of the STM package (unbalanced data of Noor et al. 2016, with the
  substrate kcat of the two aconitase reactions set to 19.6 and 71 1/s).
  Changed since then (notes at the top of the file and in its column `!Comment`): 2026-11-21, misplaced BRENDA kcat
  values of ICD, PDH, ZWF, PGD, TIM removed and TAL moved to the reverse slot (old BRENDA label swap); 2026-11-22, TIM
  reverse kcat (GAP -> DHAP) 4500 1/s added as a second value besides 250 1/s (supported by chicken muscle TIM,
  Putman et al. 1972: kcat 4270 1/s for GAP -> DHAP, 432 1/s for DHAP -> GAP). The balanced parameter set
  (`balanced_parameters/`) was recomputed after this change (see its README).
* `escherichia-coli_example_reference_state.mat`: recomputed on 2026-11-13 from the repaired ECM model.
* Full history of all versions: the README of the model collection folder `escherichia-coli-noor-2016` (local model collection of the author).
