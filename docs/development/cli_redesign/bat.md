# fastBAT, mBAT and ACAT — new CLI specification

> **Status: implemented.** The commands are the top-level entries `gcta64
> fastbat`, `gcta64 mbat`, and `gcta64 acat`, and no other entry point
> remains: the raw flags and the old subcommand spellings have been removed
> from the binary. Typed configurations call `SBATWorkflow`,
> `MBATWorkflow`, and `acat_func` directly; there is no
> canonical-legacy-argv translation. The pinned legacy reference binary
> (build-time `GCTA_LEGACY_REFERENCE`) keeps the retired raw spellings only as
> the historical oracle of the typed differential tests.

## fastBAT and mBAT syntax

    gcta64 fastbat gene <ma> <gene-list> [options]
    gcta64 fastbat set <ma> <set-list> [options]
    gcta64 fastbat segment <ma> [size] [options]
    gcta64 mbat gene <ma> <gene-list> [options]
    gcta64 mbat set <ma> <set-list> [options]

Every action requires `--out <prefix>` and exactly one of `--bfile` or
`--mbfile`. The shared sample, marker, frequency-update, and thread options are
the `NextOptions` slice used by the other typed families. `<ma>`, `<gene-list>`,
and `<set-list>` are existing files. Help exits 0; usage errors exit 2 before a
log or data read; workflow failures exit 1 after opening `<out>.log`.

`--window-kb` is available on gene actions, defaults to 50, accepts `[0, 1000]`,
and is multiplied by 1000 exactly once by the runner. `segment` takes an
optional size in kb, default 100, range `[10, 10000]`. All actions accept
`--write-snpset`, `--ld-cutoff`, and `--genomic-control auto|<value>`. The LD
option is the legacy r-squared value, finite and greater than 0.01, default 0.9;
the typed runner locally applies `sqrt` before setting the workflow field.
Genomic control is unset by default and accepts `auto` or a finite value in
`[1, 10]`. The parser sets them directly on the fastBAT/mBAT workflow options;
they never pass through COJO fields (the old COJO raw-flag layer has been
deleted).

mBAT additionally accepts `--svd-gamma` (finite, greater than 0.8, default 0.9)
and `--print-all-p`. Both workflows receive `frequency_threshold_ = 0.2`.
Options that do not belong to an action are usage errors rather than ignored
modifiers.

Primary artifacts:

| Action | Artifact | Optional SNP-set artifact |
|---|---|---|
| fastBAT gene | `<out>.gene.fastbat` | `<out>.gene.snpset` |
| fastBAT set | `<out>.fastbat` | `<out>.snpset` |
| fastBAT segment | `<out>.seg.fastbat` | `<out>.seg.snpset` |
| mBAT gene | `<out>.gene.assoc.mbat` | `<out>.gene.snpset.mbat` |
| mBAT set | `<out>.set.assoc.mbat` | `<out>.set.snpset.mbat` |

Legacy triggers map as follows: `--fastBAT` plus `--fastBAT-gene-list`,
`--fastBAT-set-list`, or `--fastBAT-seg` becomes the corresponding fastBAT
action; `--mBAT-combo` plus its gene/set option becomes mBAT gene/set.
`--fastBAT-wind` and `--mBAT-wind` become `--window-kb`; the write, LD, SVD, and
print modifiers map to their lower-kebab-case forms. Separate actions replace
legacy gene-before-set-before-segment trigger precedence.

## ACAT syntax and output semantics

    gcta64 acat --gene-list <file> --snp-list <file> --out <filename> [options]

ACAT requires existing gene/SNP list files. `--max-maf` is finite and in
`(0, 0.5]`, default 0.01; `--min-mac` is a nonnegative integer, default 20;
`--window-bp` (alias `--wind`) is a nonnegative integer bp extension, default
0. `--out` has the explicit `--out-file` alias; both name the exact output
file. The runner calls `acat_func` directly with those values.

Unlike every genotype-based typed command, ACAT `--out` (or `--out-file`) is
the complete output filename, not a prefix. It creates no `<out>.log`, opens no
normal GCTA log, and does not expose `--threads` or genotype filters.
Help/usage/runtime exit codes remain 0/2/1, respectively; runtime failures
from `acat_func` retain their diagnostics without adding normal log semantics.

## Verification

`cli.bat_cli` pins defaults, positional mapping, all action-specific and shared
options, operation conflicts, help, usage errors, and non-finite rejection.
`cli.typed_bat.artifacts` compares every fastBAT/mBAT action and ACAT against its
legacy invocation byte for byte, with representative 1/4-thread runs and exact
ACAT output filenames. `cli.typed_bat.errors` preserves help 0, usage 2 before
log/data, workflow runtime 1 with a log, and ACAT runtime 1 without one.
Existing `workflow.fastbat`, `workflow.mbat`, `analysis.acat`, and legacy command
oracles are not removed or rewritten.
