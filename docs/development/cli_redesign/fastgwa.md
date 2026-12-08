# fastGWA — new CLI specification

> **Status: implemented.**
> The commands are the top-level `gcta64 fastgwa ...` entry. CLI11 fills a
> local typed command, which is mapped directly onto `FastFAM::Options` and
> the typed `Pheno`/`Marker`/`Geno`/`Covar` reader options. Neither legacy
> argv nor the removed static v2 registration path is used by a typed run.
> The raw `--fastGWA-*` flags have been removed from the binary; the pinned
> legacy reference binary (build-time `GCTA_LEGACY_REFERENCE`) keeps them only
> as the historical oracle of the typed differential tests. Scientific
> formulas, output formats and baselines are unchanged; typed runs must
> reproduce the reference's primary artifacts byte for byte. The
> machine-readable companion is the `fastgwa` family in
> `tests/cli_capability_ledger.json`.

Help exits 0. Parse and usage errors exit 2 before a log is opened or analysis
data is read. After validation, runtime failures keep the existing diagnostic
and exit 1 with `<out>.log`. All option names are lower-kebab-case and every
explicit real or real-list element must be finite; NaN and either infinity are
usage errors.

## Commands and mode rules

    gcta64 fastgwa lr [options]
    gcta64 fastgwa mlm [options]
    gcta64 fastgwa exact [options]
    gcta64 fastgwa binary [options]
    gcta64 fastgwa load-model <model-prefix> [options]

| Command | Existing implementation | Phenotype | Sparse GRM |
|---|---|---|---|
| `lr` | `--fastGWA-lr`, ordinary linear regression | required `--pheno` | forbidden |
| `mlm` | `--fastGWA-mlm`, quantitative GRAMMAR-Gamma (GRAM) approximation | required | required `--grm-sparse` |
| `exact` | `--fastGWA-mlm-exact`, exact V-inverse association test | required | required |
| `binary` | `--fastGWA-mlm-binary`, GLMM with SPA | required; normally `--mpheno 2` for the second trait | required |
| `load-model` | `--load-model`, using `.mdl.bin` or `.mdl.bin2` detected at runtime | embedded in the model | embedded in the model |

`--fastGWA` and `--fastGWA-gram` are obsolete runtime errors in the old
interface, not valid modes, and have no typed command. GRAM remains implemented
by `mlm`. `load-model` rejects phenotype, covariate, sparse-GRM, analysis-mode,
variance and inverse controls that the model already embeds. `--model-only` is
available on the four fitting commands and cannot be combined with model
loading. The GLMM (`binary`) burden second step is a valid capability:
`fastgwa load-model <model> --bfile <prefix> --burden --set-list <genes>`
reproduces the reference's per-gene table byte for byte
(`analysis.fastgwa_matrix.burden_features`). Burden over the LR/MLM/exact
models crashes inside the pinned reference's set-based kernel
(`FastFAM::process_fam_reg` reads GLMM/SPA state that model loading never
initializes); the typed command keeps that a clean runtime error instead of a
crash, and the reference crash is a recorded known issue, not a capability
verdict (docs/development/known_issues.md).

## Typed genotype input

Exactly one source is required on every command:

| Option | Input files consumed by the existing readers |
|---|---|
| `--bfile <prefix>` | `.bed/.bim/.fam` |
| `--mbfile <list>` | list of PLINK binary prefixes |
| `--bgen <file>` | BGEN, its `.bgi` index and `--sample` |
| `--mbgen <list>` | list of BGEN paths and `--sample` |
| `--pfile <prefix>` | `.pgen/.pvar/.psam` |
| `--bpfile <prefix>` | `.pgen/.bim/.fam` |
| `--mpfile <list>` | list of PGEN prefixes with PVAR/PSAM companions |
| `--mbpfile <list>` | list of PGEN prefixes with BIM/FAM companions |

`--sample <file>` is required for `--bgen`/`--mbgen` and rejected for every
other source. BGEN uncompressed, zlib and zstd payloads all use the existing
`BgenVariant`/`BgenPayload` decoder. PGEN hard calls and records carrying dosage
use the existing `PgenReader` path. The deferred PgenReader allocation leak is
not hidden or repaired by this CLI work.

The shared filter slice is `--keep`, `--remove`, `--extract`, `--exclude`,
`--chr`, `--autosome`, `--autosome-num`, `--update-ref-allele`, `--update-freq`
and `--update-sex`. Defaults and file semantics are those of the
v2 readers. `--maf` is finite in `[0, 0.5]` and `--max-maf` is finite in
`(0, 0.5]`, with `--maf <= --max-maf`; their defaults are 0 and 0.5. `--geno` and `--info` are in
`[0, 1]` and default to 1 and 0. `--dc` is in `[-1, 1]` and defaults to -1.
Explicit `--maf 0` or `--geno 0` has the legacy side effect of enabling
`--nofilter`; an unset zero default does not.

`--hard-call-thresh` is finite in `[0, 1]` and defaults to 0.9, and
`--dosage-call` retains its legacy precedence. They are accepted as BGEN input
compatibility options, but the fastGWA association loop remains dosage-based;
neither option silently converts that loop to hard calls. The allow-listed
`--dosage` spelling has no v2 reader and is omitted as a no-op. Traditional
MACH/BEAGLE dosage conversion, raw conversion, and sparse/partition GRM
construction are separate packages and are not reimplemented here.

## Phenotype and covariates

On `lr`, `mlm`, `exact` and `binary`, `--pheno <file>` is required and
`--mpheno <n>` selects a 1-based trait column (default 1). The covariate options
are `--qcovar`, `--covar`, `--rcovar`, `--covar-maxlevel` (default 33),
`--joint-covar`, `--save-pheno` and the diagnostic `--test-covar`.
`--envir <file>` enables the G+GxE two-degree-of-freedom analysis on
`lr`/`mlm`; it is rejected on `exact` and `binary`. The exact-plus-environment
combination is not a valid legacy capability: the pinned reference crashes
inside the association kernel, so the typed parser reports a usage error instead of
reproducing that crash. Covariates and model inputs are not repeated on
`load-model`.

## Output and analysis modifiers

Every command requires `--out <prefix>` and accepts `--threads <n>` in
`[1, 1000]` (default `OMP_NUM_THREADS`, otherwise 1). `--seed` is a nonnegative
32-bit integer, default 0 for the existing sample-ID-derived seed. `--save-bin`
selects `.snpinfo/.bin` output and `--nofilter` writes NA rows instead of
removing filtered markers. The following options compose only where the
existing workflow gives them a role:

| Option | Default / range | Commands and interaction |
|---|---|---|
| `--model-only` | off | all fitting commands; writes a model and skips association |
| `--save-residual` | off | `mlm`; legacy `--save-fastGWA-mlm-residual`; writes residual and gamma |
| `--c-inf`, `--c-inf-no-filter` | off | `mlm` and `binary`; tuning confidence output/filter policy |
| `--est-vg <method>` | `REML` | `mlm`/`exact`; `REML`, `HE`, `MCREML`; MCREML with `--envir` remains a runtime error |
| `--ge <G> <E>` | unset | `mlm`/`exact`; two finite variance components, skipping estimation |
| `--force-gwa` | off | `mlm`/`exact`; retains MLM after a nonsignificant or negative Vg estimate |
| `--h2-limit <x>` | 1.6 | `mlm`/`exact`; finite REML upper limit |
| `--reml-detail` | off | `mlm`/`exact`/`binary`; writes the REML trace when estimation runs |
| `--rel-only` | off | `mlm`/`exact`; related-pair HE estimation |
| `--inverse <method>` | `ldlt` | `exact`; accepts `ldlt`, `llt`, `cg`, `pardiso`, `tcg`, `lscg`, `inv-t1`; non-LDLT exact fits retain the runtime unknown-method error |
| `--save-inv` | off | `exact`; saves the V inverse and skips association |
| `--load-inv <prefix>` | unset | `mlm`/`exact`; loads `.grm.id/.grm.inv`, including the legacy LR sentinel |
| `--grid-size <n>` | 11 | integer >=2 with `--envir` |
| `--optimal-rho` | off | with `--envir`; writes the selected rho |
| `--no-sandwich` | off | with `--envir`, and on `load-model`; legacy `--noSandwich` |
| `--cv-threshold <x>` | 0.1 | finite >0 on `binary` |
| `--tao-start <x>` | 0 | finite >=0 on `binary` |

The seven legacy inverse spellings (`--ldlt`, `--llt`, `--cg`, `--pardiso`,
`--tcg`, `--lscg`, `--inv-t1`) merge into `--inverse`. Only LDLT is implemented
by the current scientific workflow; exposing the other names does not turn
their existing runtime failure into a parse success story or silently select a
different solver.

`--no-marker` is stored but never read by FastFAM and is omitted.
`--gwa-no-constrain` is omitted because the implementation already sets
`no_constrain` unconditionally. The obsolete triggers and all legacy-spelled
options are unknown options under the typed command, not aliases into the
removed raw-flag parser.

## Artifacts and side effects

With `<out>` as the required prefix:

| Artifact | Condition |
|---|---|
| `<out>.fastGWA` | ordinary association or loaded-model result |
| `<out>.fastGWA.snpinfo`, `<out>.fastGWA.bin` | `--save-bin` association |
| `<out>.fastGWA.fastGWA.residual`, `<out>.fastGWA.fastGWA.gamma` | `mlm --save-residual` |
| `<out>.fastGWA.cinf` | `--c-inf` |
| `<out>.fastGWA.reml` | `--reml-detail` when REML runs |
| `<out>.fastGWA.cphen` | `--save-pheno` with covariates |
| `<out>.fastGWA.optimalrho` | `--optimal-rho` with a mixed GxE fit |
| `<out>.fastGWA.mdl.id`, `<out>.fastGWA.mdl.bin` | quantitative/LR/exact `--model-only` |
| `<out>.fastGWA.mdl.id`, `<out>.fastGWA.mdl.bin2` | binary `--model-only` |
| `<out>.fastGWA.grm.id`, `<out>.fastGWA.grm.inv` | `exact --save-inv` |
| `<out>.log` | every run that passes parsing |

`--test-covar` retains its console/log diagnostics and does not change the
association model. Files are compared only when the workflow documents them
for the scenario; no absent primary artifact is invented for model-only,
save-inverse or save-binary runs.

**Preserved model-container defect:** the existing `MDLHeader` writer leaves
padding and some LR/GRAM fields uninitialized, so even two legacy-only writes
of the same model can differ byte for byte. Model containers are therefore not
presented as deterministic differential artifacts. Every model-only scenario
still runs and checks the model magic and `.mdl.id` byte identity, then loads
the model and compares the resulting primary `.fastGWA` byte for byte. This is
not a numeric normalization or a replacement baseline; the raw-container
limitation remains an explicitly reported deviation. Residual, gamma, REML,
CINF, conditioned-phenotype and inverse side artifacts remain byte-compared.

## Alias and no-op audit

| Legacy spelling | Next spelling | Resolution |
|---|---|---|
| `--fastGWA-lr` | `fastgwa lr` | command alias |
| `--fastGWA-mlm` | `fastgwa mlm` | command alias; quantitative GRAM |
| `--fastGWA-mlm-exact` | `fastgwa exact` | command alias |
| `--fastGWA-mlm-binary` | `fastgwa binary` | command alias |
| `--load-model <prefix>` | `fastgwa load-model <prefix>` | command alias |
| `--save-fastGWA-mlm-residual` | `--save-residual` | rename, MLM only |
| `--noSandwich` | `--no-sandwich` | lower-kebab rename |
| seven inverse flags | `--inverse <method>` | merged method option |
| `--fastGWA`, `--fastGWA-gram` | none | unsupported obsolete errors |
| `--burden`, `--set-list` | `--burden`, `--set-list` on `load-model` | renames; GLMM chain is the valid oracle, LR/MLM/exact crash on the reference (known issue) |
| `--no-marker`, `--gwa-no-constrain`, `--dosage` | none | accepted legacy no-ops, omitted |
| `--noblas`, `--num-vec`, `--trace-exact` | none | no fastGWA capability; not claimed |

## Verification matrix

`cli.fastgwa_cli` covers defaults, every action/source/modifier, finite values,
aliases, ranges and interaction errors. `cli.typed_fastgwa.artifacts` runs the
reference's retired raw invocation and the typed invocation of the same analysis and compares
primary artifacts and deterministic residual/inverse side effects byte for
byte, with model load roundtrips as described above. Its matrix includes every input spelling, BGEN none/zlib/zstd payloads,
PGEN hard-call/dosage and multi-file input, all four fitting modes, model
roundtrips, GRAM residual/confidence output, Vg estimators, joint/test
covariates, GxE, save/load inverse and save-binary output, with
representative 1- and 4-thread pairs. `cli.typed_fastgwa.errors` pins help 0,
usage 2 without a log and runtime 1 with a log, including the
exact-plus-environment rejection and the unknown `--inverse` method.
`analysis.fastgwa_matrix.burden_features` carries the typed GLMM burden chain
against the reference and the LR-model clean-runtime-error negative; the
reference's LR/MLM/exact burden crash is not reproduced.

MCREML seeds its Monte Carlo vectors from `system_clock::now()`, so a fixed
`--seed` alone cannot make two processes byte-identical. On Linux the artifacts
test preloads a test-only interposer that returns one fixed clock value for
both entry points; the scientific code and output are unchanged. Other
platforms print the explicit interposition requirement instead of claiming a
byte comparison.

Existing scientific oracles remain authoritative: `analysis.fastgwa_oracle.*`,
`analysis.fastgwa_matrix.*`, `analysis.fastgwa_bgen_info`,
`analysis.fastgwa_reml_detail`, `analysis.fastgwa_rare_spa`,
`analysis.fastgwa_binary_diagnostics`, `analysis.fastgwa_he_envir`,
`model.envir_sandwich`, `model.envir_nosandwich`, `model.*_roundtrip`,
`workflow.fastgwa_*`, `binary.fastgwa_lr`, `binary.fastgwa_glmm`,
`format.bgen_compression`,
`format.pgen_hardcall`, `format.pgen_dosage` and `format.mpfile`. The pinned
legacy reference differentials guard the retired raw spellings; no baseline is
regenerated to conceal a difference.
