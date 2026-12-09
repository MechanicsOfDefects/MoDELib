# python/srcd: the SRCD module's scripts

Spatially resolved cluster dynamics of zircaloy, rebuilt on MoDELib's infrastructure (the migration plan, Overleaf
project of the zircaloy SRCD manuscript, `srcd_migration_plan/srcd_migration_plan.tex`). Nothing here imports AIMMS.

| Path | What it does |
|---|---|
| `tools/convert_parameters.py` | Writes `Library/SRCD/*.txt` from an AIMMS run's parameter record (standard library only). |
| `validation/export_aimms_references.py` | Writes the AIMMS reference bundles from an export of AIMMS at the pinned commit and the run records. Used by the author, who has AIMMS; run it with an interpreter on which AIMMS is not installed (`python3 -I`). |

## The parameter file

```
python3 -I python/srcd/tools/convert_parameters.py RUN_DIR Library/SRCD/Zircaloy2_Harte_573K.txt
```

`RUN_DIR` is a run of AIMMS at `908940e` (`parameters_used.json`, `provenance.json`, `specimen_fit.json`). The record
says `provisional` because AIMMS resolves the stage-m values as overrides of its trial table: every fitted value is an
override, and only four structural entries (equal one-third shares of the a-loop families and the tie
`epsilon_a_v = epsilon_a`) come from the trial file. The converter refuses a record that takes anything else from it.

The specimen's own values (Harte's `epsilon_a,g` and `s_mat,g`) are conditions of the run, not kernel inputs, and the
file keeps them in a section of their own.

## A reference bundle

```
python3 -I python/srcd/validation/export_aimms_references.py \
    --aimms-export AIMMS_EXPORT --run RUN_DIR --case pr01_derived_quantities \
    --out tests/srcd/reference/pr01_derived_quantities
```

`AIMMS_EXPORT` is `git archive 908940e material_models/__init__.py material_models/radiation_damage aimms solvers
geometry interfaces backend`, extracted outside every repository. The script refuses to run when a module comes from
anywhere but the export, checks that the export resolves the run's kernel inputs bit for bit, computes each case twice
and refuses unless both agree bit for bit, and writes `arrays.npz`, `values.json` and `manifest.json` (the SHA-256 of
every file and the run record it read).
