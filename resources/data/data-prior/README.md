Prior distributions for model balancing
---------------------------------------

The prior table `mb_prior.tsv` (in SBtab format) contains default information about priors, error bars, and constraints used in model balancing. The file is a modified version of the prior table `mb_prior_Liebermeister-Noor-2021.tsv` (before 2026-11-17: `mb_prior_ORIGINAL.tsv`) used in parameter balancing (see www.parameterbalancing.net).

## Versions (since 2026-11-22)

Prior tables are not changed in place any more; each version is a separate file (table attribute `Version`):

| File | Version | Used for |
|---|---|---|
| `mb_prior_2021-04-16.tsv` | 2021-04-16 | table of 2021-04-16 (commit e450d2e0, `cmb_prior.tsv`); used for the model balancing results `e_coli_noor_2016`, `e_coli_three_states` (2021-04-16; recomputed with it on 2026-11-22). `StandardConcentration='1mM'` added 2026-11-22 |
| `mb_prior_2021-04-17.tsv` | 2021-04-17 | table of 2021-04-17 (commit 46c16fe0, `cmb_prior.tsv`); used for `escherichia-coli_balanced_parameters.tsv` (2021-04-17; recomputed with it on 2026-11-22). `StandardConcentration='1mM'` added 2026-11-22 |
| `mb_prior_2021-07.tsv` | 2021-07 | table changed on 2021-07-02 (kcat prior geometric std 1000, see change log), with the changes of 2026-11-13/17; default until 2026-11-22 |
| `mb_prior_2026-11.tsv` | 2026-11 | as 2021-07, but prior geometric std of substrate and product catalytic rate constants 1000 -> 30; default from 2026-11-22 |
| `mb_prior.tsv` | (default) | symbolic link to the current default version (`mb_prior_2026-11.tsv`); returned by `mb_prior_file` |

Results that must be reproducible should name the version file explicitly (not `mb_prior.tsv`). Result files of model balancing and
parameter balancing contain a copy of the prior table used (table `PriorTable`) and state it in the attributes `PriorTable` (file name;
for `mb_prior.tsv` the name of the real file), `PriorTableVersion` (attribute `Version`) and `PriorTableChecksum`
(`sha256:...`, computed automatically from the bytes of the prior file; check by hand with `sha256sum <file>`). Any change of a
prior file, even of a comment line, changes its checksum: therefore, never edit a version file; make a new version instead.

## Change log

* replaced KM min 0.0000001 -> 0.00001
* replaced KM geom std 20 -> 5
* replaced Keq geom std 100 -> 1e8
* replaced concentration of enzyme geom mean 1 -> 0.001 (mM)
* replaced concentration geom mean 0.1 -> 0.3 (mM)
* replaced concentration min 10^-6 -> 10^-7 (mM)
* replaced product catalytic rate constant min 0.01 -> 0.005
* replaced substrate catalytic rate constant geom std 50 -> 1000
* replaced product catalytic rate constant geom std   50 -> 1000
* replaced DataGeomStd replaced for all quantities 1.2 -> 1.5
* 2026-11-13: standard concentration 1 M (attribute StandardConcentration='1M'; before: 1 mM); standard Gibbs free energy of reaction: prior std 500 -> 45.66 kJ/mol, bounds +-1000 -> +-45.66 kJ/mol (= RT ln 1e8, matching the Keq bounds); Keq min 1e-10 -> 1e-8
* 2026-11-17: Michaelis constant product min 1 -> 0.001 (as in the parameter balancing prior)
* 2026-11-22: versioned files (see above); `mb_prior.tsv` is a link to the default version; new default version 2026-11: substrate/product catalytic rate constant prior geom std 1000 -> 30
