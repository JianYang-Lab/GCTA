# Development guide

See [Known issues](known_issues.md) for documented defects and preserved legacy quirks before changing analysis code.

## Source layout

The v2 implementation uses mirrored source and header directories:

```text
src/individual/            include/individual/
src/individual/formats/    include/individual/formats/
src/summary/               include/summary/
src/analysis/<family>/     include/analysis/<family>/
src/infra/                 include/infra/
legacy/                    v1 implementation and fallback option parser
```

Current module groups include:

- `individual`: phenotype, marker, genotype and covariate processing; `individual/formats` holds BGEN variant metadata, compressed payload, dosage decoding, and the PLINK/BGEN readers and writers.
- `summary`: summary statistics, reference genotypes and association summary output.
- `analysis/he`: HE regression on sparse relationships and vectorized pair products.
- `analysis/fastbat`: self-contained saddlepoint approximation with caller-supplied means, plus fastBAT and mBAT.
- `analysis/eqtl`: expression input, ERM, and eCOJO.
- `analysis/mendelian_randomization`: GSMR and mtCOJO.
- `analysis/grm`: GRM construction, manipulation, sparse GRM input and relationship I/O.
- `infra`: common numeric helpers, compressed streams and matrix operations.

The legacy PC-adjustment workflow still uses shared legacy summary support. `StatFunc` and string utilities have not been fully consolidated and must not be replaced merely for architectural symmetry.

## Option dispatch

`src/main.cpp` registers modules in a fixed order. A module implements:

- `registerOption(options)`: consumes its options and returns whether it claims the main analysis slot.
- `processMain()`: constructs its data objects and runs the analysis.

Only one main module may run. A main module is selected only when every command-line flag is listed in `supported_flagsV2`; otherwise the command falls back to `legacy/option.cpp`. When two modules share an input flag, only the module that actually runs should consume it. Preserve existing CLI flags and fallback behavior when adding a module.

Use `Pheno`, `Marker`, and `Geno` for v2 genotype input. `Geno::loopDouble()` accepts extracted-marker indices, while marker-management functions may use raw BIM indices; do not mix these index spaces. For ordinary BED input, centered and standardized `GenoBufItem::geno` values use allele-frequency scaling, matching the legacy GSMR convention.

## Build rules

CMake discovers sources recursively with `CONFIGURE_DEPENDS` and creates a library name from each source basename. Keep basenames unique across directories and declare inter-library dependencies explicitly. A new directory does not by itself prevent target-name collisions.

The Linux install rule sets `gcta64`'s install RPATH directly on the target. It contains `$ORIGIN/../lib` and external link directories, including the configured MKL path.

## Regression requirements

Run tests after each change:

```sh
cmake --build build/Release -j 4
ctest --test-dir build/Release --output-on-failure -j 4
```

For a clean validation build, configure a separate Release directory and run the same tests plus `install.runtime`.

When migrating a workflow:

1. Add regression tests against the legacy implementation first. Use independent numerical oracles where practical; exit-code-only tests are insufficient for statistical code.
2. Cover primary outputs, errors, exit status, input subsets, and 1/4-thread agreement. Prioritize main workflows and high-risk branches rather than every flag combination.
3. Move the implementation without changing formulas or output formats, then compare v1/v2 results while both paths exist.
4. Confirm that tests enter the intended v2 path rather than silently falling back to v1.
5. Delete the legacy implementation in a separate commit only after compatibility is established. Do not rewrite baselines to hide differences.

Deterministic binary outputs should match byte-for-byte. Text results should be compared at their written precision, with documented handling for known nondeterministic fields.

## Deferred known issues

### PgenReader 64-byte leak

Deferred by the user on 2026-11-18; do not suppress the leak report or patch `third_party/` without permission.

LeakSanitizer reports a 64-byte allocation from `third_party/Pgenlib/PgenReader.cpp:131` in `PgenReader::Load()`. The allocation is held by the local `pgfi_alloc` pointer, while `PgenReader::Close()` has no access to that pointer and cannot release it safely through the existing public interface. Resolving the issue requires permission to patch or update the third-party reader, or approval to redesign the first-party genotype reader.

The current reproduction log is `/tmp/opencode/pgenreader-current-lsan.log`. To reproduce in the configured Linux sanitizer environment:

```sh
cmake --build build/Sanitizer --target gcta64
env LD_PRELOAD="$(gcc -print-file-name=libasan.so.8)" \
    ASAN_OPTIONS='detect_leaks=1:halt_on_error=1' \
    build/Sanitizer/gcta64 \
    --bfile tests/data/gcta_legacy/toy \
    --freq \
    --out /tmp/gcta-pgenreader-leak \
    --thread-num 1
```

The analysis itself completes, after which LeakSanitizer reports `64 byte(s) leaked in 1 allocation(s)` with `PgenReader::Load()` in the allocation stack.
