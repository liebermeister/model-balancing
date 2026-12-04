# Changelog

Version numbers have the form MAJOR.MINOR.PATCH. MAJOR changes when existing calls may stop working.

## Unreleased

- Default initial point (2026-12-03): `initial_values_variant` = `preposterior_mode` (was `polytope center`) in `model-balancing_Config.tsv`; in benchmarks with artificial data (same optimum in all cases), the optimisation from the preposterior mode was faster for the E. coli model (2 states: 5.8 vs 7.4 s, 10 states: 40 vs 55 s; means over 3 data sets) and for the toy models with 2 states, and 10-20% slower for the toy models with 10 states (benchmark: `~/projekte/model_balancing/benchmark-separate-states-2026-12/` (local project folder)). The Config table now differs from the copy in the Python package in this line (the Python code does not use the option)
- New initial value variant `separate_states` (2026-12-03, new function `mb_separate_states_init`): model balancing for each metabolic state separately, then the log kinetic constants are averaged (option `separate_states_combination`: `mean` or `precision`, weighted with the curvature of the log posterior) and the concentrations of the single-state runs are used; a combined point that violates constraints is projected onto the feasible region in `mb_estimation`. Experimental: in the benchmarks it did not save time (the single-state runs cost more than the faster final optimisation)
- `mb_escherichia_coli_c_init` (2026-12-03): returns the E. coli-specific adjustments for artificial data (fluxes scaled by 0.001, concentration lower bound 1e-7 mM, kcat bounds widened; new fifth output `mb_options`), which were set before in the project script `mb_artificial_data.m`
- `mb_load_model_and_data` (2026-11-22, later): missing fluxes are projected after loading the concentration bounds, and the projection respects the driving forces known from the Keq data, the metabolite data and the bounds (fluxes never run against them; `mb_project_fluxes` passes them to `project_fluxes`, new optional argument `project_pars`)
- Davidi 2016 flux data (`resources/data/data-organisms/escherichia-coli/data-omics/davidi_2016/Davidi_2016_flux_mmolgCDW_s_KEGG_IDs.tsv`, 2026-11-22): row PGK_reverse annotated as `["R01512","orientation-reversed"]` (it is the reverse of KEGG R01512); needed since mnt `load_state_data_for_network` converts fluxes by these orientations (which also corrects the sign of the PPC flux for the E. coli Noor 2016 model)
- E. coli Noor 2016 model file `escherichia-coli_noor_2016.tsv` (2026-11-22): one row per parameter again (two TIM product kcat rows broke `sbtab_to_network`); TIM product kcat 1500 1/s = geometric mean of the data values 250 and 9000 1/s (both in the kinetic data file)
- `mb_project_fluxes` (2026-11-22, later): the projection procedure (weak prior for unknown fluxes, stds for known fluxes without std) moved to mnt `project_fluxes` (new defaults there), so that all Matlab code projects fluxes in the same way; `mb_project_fluxes` calls it with its default options. Known fluxes without std now get the std of `guess_flux_std` (before, on 2026-11-22: 0.2 |v|); Vstd of known fluxes is returned as given
- E. coli Noor 2016 kinetic data (2026-11-22, later): TIM kcat values replaced by E. coli literature values (product kcat GAP -> DHAP 4500 -> 9000 1/s, Alvarez et al. 1998; substrate kcat DHAP -> GAP 150 1/s, Davidi et al. 2016; the second product kcat 250 stays); same change in the model file. Balanced set and project results recomputed (previous versions kept)
- Prior tables (2026-11-22): versioned files in `resources/data/data-prior/` (table attribute `Version`): `mb_prior_2021-04-16.tsv` (used for the model balancing results of 2021-04-16), `mb_prior_2021-04-17.tsv` (used for `escherichia-coli_balanced_parameters.tsv` of 2021-04-17), `mb_prior_2021-07.tsv` (the previous default), `mb_prior_2026-11.tsv` (new default; `mb_prior.tsv` is now a symbolic link to it: as 2021-07, but prior geometric std of substrate and product catalytic rate constants 1000 -> 30). `mb_prior.tsv` therefore differs from the copy in the Python package (which still has the version 2021-07). Results change
- New option: prior table file as second argument of `mb_default_options(flag_artificial, parameter_prior_file)`; stored in `mb_options.parameter_prior_file` and `mb_options.parameter_prior_version`; `mb_load_model_and_data` has a new optional last argument `parameter_prior_file` (the model scripts pass `mb_options.parameter_prior_file`)
- Result documents (`balanced_model.tsv`, written by `mb_save_results`) contain the prior table used (table `PriorTable`) and the options (table `ConfigureModelBalancing`); the table `Parameter` states the prior table in its attributes `PriorTable`, `PriorTableVersion`, `PriorTableChecksum`. Needs mnt with `mnt_prior_provenance`
- E. coli Noor 2016: kinetic data `escherichia-coli_noor_2016_kinetic_data_modified.tsv` corrected (six BRENDA kcat values in the wrong direction, old label swap); balanced set `escherichia-coli_balanced_parameters.tsv` recomputed with the prior table of 2021-04-17 (old version in `INCORRECT-OLD-VERSIONS/`)
- `mb_project_fluxes` (2026-11-22): unknown fluxes get a weak prior in the flux projection (mean 0, std 100 times the mean std of the known fluxes; option `prior_for_unknown_fluxes` of mnt `project_fluxes`), and known fluxes without std get 0.2 |v|. Before, unknown fluxes were unpenalized and unbounded, so the completed fluxes were not unique (they depended on the solver) or the projection failed (quadprog exitflag -3, e.g. for the Davidi 2016 fluxes of the E. coli three-state model). Completed fluxes change
- E. coli Noor 2016 kinetic data (2026-11-22): TIM reverse kcat (GAP -> DHAP) 4500 1/s added as a second value besides 250 1/s (BRENDA value removed from the forward slot on 2026-11-21; chicken muscle TIM: 4270 1/s for GAP -> DHAP, 432 1/s for DHAP -> GAP, Putman et al. 1972; central value and references: `~/models/biological-data/kinetic-data/literature-values/`). The same kcat corrections (ICD, PDH, ZWF, PGD, TAL, TIM) were made in the model file `escherichia-coli_noor_2016.tsv`. The balanced set was recomputed (only the TIM values change; mnt `kinetic_data_load` now combines repeated values by their geometric mean: 1061 1/s); previous version in `INCORRECT-OLD-VERSIONS/` (suffix `_2026-11-22b`). The model balancing results of 2026-11-22 (project folder) were made with the previous set

- `model-balancing_Config.tsv`, `model-balancing_Definition.tsv` and `resources/data/data-prior/mb_prior.tsv` are now copies of the originals in the Python package (gitlab.com/eladnoor/model-balancing, `src/model_balancing/data`, branch `wolfram-corrections`). New Keq prior: dmu0 = 0 kJ/mol at 1 M (std 45.66 kJ/mol), Keq bounds 1e-8 to 1e8 at 1 M, dmu0 bounds +-45.66 kJ/mol (before: Keq median 1 at 1 mM, bounds 1e-10 to 1e8, dmu0 bounds +-1000 kJ/mol). Results change (old results: `~/matlab/projects/model_balancing/BACKUP_results_before_standard_concentration_1M_2026-11-13`). The copy `python-sbtab-to-json/data/mb_prior.tsv` of the old converter is unchanged
- Kinetic data files written by model balancing (`data_kinetic.tsv` in result folders, artificial data of the demo scripts and of `resources/models/*/matlab/*_make_data.m`) use the convention `keq_standard_concentration`. Needs mnt with the argument `standard_concentration` of `save_kinetic_and_state_data`
- `matlab-python-comparison`: uses the converter and solver of the Python package (`model_balancing.sbtab_to_json`; `compare_json.py` now needs the src folder of the package as second argument) instead of `python-sbtab-to-json`; `matlab_side.m` takes the convention from the Config file and also writes the results as SBtab files (folder `sbtab`); ln Keq in `*_matlab.json` is given in this convention (field `standard_concentration`). `compare_objective.py`: no known issues left (the Python package, branch `wolfram-corrections`, leaves zero-flux reactions out of the enzyme score, fixed the regulation term and uses beta^2); all 70 checks pass on the 10 cases
- Standard concentration of equilibrium constants: new option `keq_standard_concentration` (default `1 M`, Config file `model-balancing_Config.tsv`, the same option as in the Python implementation). It is the convention of the JSON problem files (`cvxpy_problem_data_structure` converts the Keq values, bounds, data and priors from the internal 1 mM; field `standard_concentration`), and the convention assumed for kinetic data files that do not declare `StandardConcentration` (passed to mnt `kinetic_data_load` as `default_data_standard_concentration`). Before, JSON files were written in 1 mM. Needs mnt with `default_data_standard_concentration`. Kinetic data files in this package (E. coli, artificial models, test model of `matlab-python-comparison` and `make_test_model.py`) now declare `StandardConcentration='1mM'`, so their values are read as before. Result files (`mb_save_results`, via ECM `ecm_save_result_sbtab`) are written in the convention `keq_standard_concentration` as well, and declare it. The prior table is read in the convention it declares: `mb_make_prior` and `mb_make_bounds` convert the prior means and bounds of Keq, for each reaction, to 1 mM (new function `mb_keq_standard_concentration_shift`; option `quantities.Keq.standard_concentration`, by default the convention of the prior table). `mb_prior.tsv` declares `StandardConcentration='1mM'`, so results do not change. Needs ECM with the option `standard_concentration` of `ecm_save_result_sbtab`
- `python-sbtab-to-json`: kinetic regulation formulae with the sign `?` (regulation of unknown type, e.g. `+ ADP ? ATP`) are parsed, and such regulators are left out, like regulators without sign; in Regulation tables, `RegulationType` `unknown` and SBO:0000596 (modifier of unknown activity) are treated in the same way
- `python-sbtab-to-json`, Regulation tables: new optional columns `RegulatorType` and `TargetType` (SBtab 1.2); rows with types other than `metabolite` (regulator) and `enzyme` (target) are skipped; `RegulatoryCoefficient` NaN stands for unknown or dual regulation. The Regulation table of the test model has the column order `!ID`, `!Regulator`, `!Target` and the new type columns
- `matlab-python-comparison`: new test case `test_model_regulation_table` (kinetic regulation given partly in the Reaction column `KineticRegulation` and partly in a Regulation table); the Matlab code and `python-sbtab-to-json` give the same JSON problem
- `python-sbtab-to-json`: Regulation tables are read with TableID `Regulation` (older files: `EnzymeRegulation`, or any table of TableType `Regulation`) and the SBtab 1.2 columns `Target`, `Regulator`, `RegulationType`, `RegulationType:SBO` and `RegulatoryCoefficient` (older columns `Reaction`, `Compound` are still read); they are added to the Reaction column `KineticRegulation`, with a warning if both are given
- Concentration bounds (table `ConcentrationConstraint`) are matched to the model metabolites by ID (column `!Compound`) in `mb_load_model_and_data`, `mb_load_and_convert_model_and_data` and `mb_model_artificial_data`; the order of rows no longer matters. Needs sbtab with `sbtab_table_get_values_by_id`
- Kinetic regulation is read from the Reaction column `!KineticRegulation` (SBtab 1.1 and 1.2, e.g. `+ ADP - PEP`) in `python-sbtab-to-json`; the old columns `!MetabolicRegulation` and `!Regulator` are still read. The test model (`matlab-python-comparison`) uses the new column, and the column `!MetabolicRegulation` was removed from `model-balancing_Definition.tsv`
- Default options in the SBtab Config file `model-balancing/model-balancing_Config.tsv` (TableID `ConfigureModelBalancing`): `mb_default_options` reads the default values from this file and from the prior table (as before, for bounds and priors), and only describes the options. Needs matlab-utils with `load_config_table` (later than 1.0.0); the dependency check warns if it is missing.
- New file `model-balancing/model-balancing_ToolInputOutput.tsv` (SBtab 1.2 table type ToolInputOutput) describing the input and output tables of model balancing (for information only; not used by the code)
All functions and files starting with `cmb_` now start with `mb_` (for example `mb_estimation`, `mb_default_options` and `mb_prior.tsv`), and the struct `cmb_options` is now `mb_options`. The folders `cmb-variables`, `cmb-file-input-output` and `cmb-cvxpy` and the demo scripts `demo_cmb_...` now use `mb` as well.

- New folder `python-sbtab-to-json`: stand-alone conversion of SBtab input files to JSON files for the python implementation
- New folder `matlab-python-comparison`: test comparing the matlab and python implementations

Bug fixes that change results for real data:

- `mb_prepare_posterior`: metabolite and enzyme levels without data now keep their prior mean and standard deviation. Before, metabolites without data kept a tightened standard deviation (when no error bars were given) and enzymes without data got a standard deviation of about 1e15
- `state_data_to_data`: the logarithm of the kinetic data errors was taken twice (`log(std_ln)` instead of `std_ln`), so kinetic data had a wrong weight and JSON files contained negative standard deviations. Example JSON files and results made before this fix are affected

Other bug fixes:

- Networks with closed cycles (rank-deficient stoichiometric matrix) can now be balanced: `mb_define_parameterisation`, `mb_estimation`, `mb_qall_to_kinetics`, `mb_make_bounds`, `mb_prepare_posterior`
- `mb_default_options`: upper bound of KA was taken from the row of the prior table for A
- New function `mb_save_json_file`, used in `demo_mb_experimental_data` (the function `save_json_file` is not part of this package)
- Tests for these fixes (`tests/test_data_handling.m`)

- `mb_estimation`: with the initial value variant `preposterior_mode`, `fmincon` could stop at the initial point (flag -2, or a wrong result without an error), because this point lay on the boundary of the allowed region. It is now moved slightly towards the polytope centre (test: `tests/test_preposterior_mode.m`)
- `mb_estimation`: the variant `flat_objective` crashed, and the variant `average_sample` ignored the result of its first run. The first run of `average_sample` also did not receive the enzyme data (`model_balancing`)
- `mb_save_results`: `true_model.tsv` contained the balanced kinetic constants instead of the true ones. The Gibbs free energies in `balanced_states.tsv` had the wrong sign, and those in `true_states.tsv` had the wrong sign for negative fluxes
- `mb_generate_artificial_data`: true reaction affinities are now given in kJ/mol, like the balanced ones (before: in units of RT)
- `mb_graphics`: option `plot_true_vs_data` crashed
- `mb_log_posterior`: infeasible points gave the score NaN instead of -inf; an unknown enzyme score type now gives an error
- `mb_objective`: wrong value for the score `neg_log_posterior` when a gradient was requested

Changes that can affect results:

- The lower bound for Keq is now `quantities.Keq.min` from the prior table (before: 1 / `quantities.Keq.max`), both here and in `python-sbtab-to-json`
- Without a constraint file, the upper bound for metabolite concentrations is now `quantities.c.max` (before: 100 times this value), both here and in `python-sbtab-to-json`

Other changes:

- `sbtab_to_json.py`: kinetic data are limited to the bounds in the prior table, as in Matlab; new option `--km-max` (default 1000 mM) for data and bounds of KM
- Example files with `e_coli` or `ecoli` in their names renamed to `escherichia-coli` (`escherichia_coli` in Matlab function and script names)
- The 36 E. coli results in `examples/results/escherichia-coli_noor_2016` were recomputed with the corrected code
- Installation notes and demo descriptions moved from `INSTALLATION` and the inner `README.md` files to the main `README.md`, which also had a wrong folder in the Quick start
- `Contents.m` moved to the folder `model-balancing`, so that `help model-balancing` works again
- New function `mb_log_posterior_gradient`: analytic gradient, used by default (option `use_gradient`, now 1; test: `tests/test_gradient.m`). The old gradient code in `mb_log_posterior` was wrong and has been removed
- The variable `true` is now called `true_model` (also in the file `results.mat`)
- Parameterisation `KV_KM_KA_KI` removed (it crashed), together with the option `parameterisation`
- Unused code commented out: `mb_read_prepared_model_and_data`, `mb_variables_to_log_posterior`, `mb_qall_to_q`, the tighter bounds in `mb_estimation`, and the computation of `gradient_V`
- Folder `resource-data` renamed to `resources`, folder `model-balancing/model-balancing` to `model-balancing/model-balancing-functions`
- Corrections in function headers and comments

## 1.0.0 (2026-10-31)

First numbered version.

- HTML documentation removed from the repository (it can be regenerated with m2html)
- Version function `model_balancing_version` and dependency check `model_balancing_dependencies`
- Improved documentation; bug fixes in demo scripts
- SBtab 1.1 options tables
- `state_data_to_data` moved here from the Metabolic Network Toolbox
- `model_balancing` checks the dependencies automatically, once per Matlab session
- `mb_estimation`: fixed misspelled variable names that crashed model balancing when the initial point had to be computed
- `model_balancing_dependencies` also checks Enzyme Cost Minimization
- Minimal test suite (folder `tests`)
- `mb_load_and_convert_model_and_data` passes the prior table of this package (`mb_prior_file`) to `sbtab_load_network_model_and_data`

The state before the cleanup of October 2026 is available under the git tag `v0.9-legacy`.
