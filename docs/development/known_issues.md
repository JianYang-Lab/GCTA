# Known issues

This page records open defects, preserved legacy quirks, platform caveats and
fixed-item resolutions. Keep it current when an item is fixed or a quirk
intentionally changes; do not "fix" a preserved quirk without an explicit
decision, because preserved quirks remain byte-identical to the pinned reference
unless ADR 0003 records a deviation. The December 2026 coverage campaign found
many of the defects below.

## Unfixed defects

| ID | Symptom | Location | Found by |
|---|---|---|---|
| K9 | The bivariate HE regression compares list positions, not GRM individuals, in its cross-trait diagonal correction; this is pinned legacy behavior, exercised by `analysis.he_matrix.bivar_missing`, `analysis.he_matrix.bivar_multigrm` and the differential in `cli.typed_he.artifacts` | `src/analysis/he/HEBivariate.cpp` | `tests/regression/test_he_matrix.py`, `tests/regression/test_new_he_cli.py` |
| K14 | A 64-byte PgenReader allocation leaks and is not suppressed; fastGWA is excluded from the selected LSan drivers listed under [Regression requirements](dev.md#regression-requirements) because every BED fastGWA run reports this leak (recipe below) | `third_party/Pgenlib/PgenReader.cpp` (`PgenReader::Load()`) | Sanitizer gate |
| K21 | The pinned legacy reference crashes (SIGSEGV in `FastFAM::process_fam_reg`, reading GLMM/SPA state that model loading never initializes) on the burden second step (`--load-model --burden --set-list`) built from an LR/MLM/exact `--model-only` save; the GLMM (`binary`) chain is valid and is the oracle. The typed command fails those models with a clean runtime error instead of reproducing the crash | `src/analysis/fastgwa/FastFAM.cpp` (reference build `2357c4a`) | burden adjudication, 2026-12; pinned by `analysis.fastgwa_matrix.burden_features` |
| K22 | PGEN X-chromosome GRM construction drifted scientifically between HEAD and the pinned reference: the typed `grm build --pfile ... --xchr` matches HEAD raw, not the reference. The X scenario is pinned by the independent numerical oracle and must not be forced to a pinned byte comparison; BGEN X and the other BGEN/PGEN builds keep the normal reference differentials | X-chromosome GRM construction (reference build `2357c4a`) | production adjudication of the BGEN/PGEN typed inputs, 2026-12; pinned by `cli.typed_grm.v2_artifacts` pgen X oracle row |
| K26 | `grm_manipulation::dosage_compensate` scales `matrix(i, j)` while testing `sex[keep[i]] * sex[keep[j]]`, so with `--keep`/`--remove` (which run before the subset) it scales the top-left block of the GRM instead of the kept entries; the pinned reference shares this across `grm write`, univariate and bivariate REML | `src/analysis/grm/GRMManipulation.cpp` | code review during the bivariate adjustment fix, 2026-12 |
| K48 | On Apple Clang the macOS `leaks` step of the sanitizer gate excludes libomp's own registration retry: when a dead process has left `/tmp/__KMP_REGISTERED_LIB_<pid>` behind, the next gcta process that gets that pid leaks one 512-byte string of the OpenMP runtime at startup (details below) | Homebrew libomp 23.1.6, `__kmp_register_library_startup()` in `libomp.dylib` | macOS leak gate, 2026-12 |

### K14: PgenReader 64-byte leak

Deferred by the user on 2026-11-18; do not suppress the leak report or patch
`third_party/` without permission.

LeakSanitizer reports a 64-byte allocation from
`third_party/Pgenlib/PgenReader.cpp` in `PgenReader::Load()`. The allocation is
held by the local `pgfi_alloc` pointer, while `PgenReader::Close()` has no
access to that pointer and cannot release it safely through the existing public
interface. Resolving the issue requires permission to patch or update the
third-party reader, or approval to redesign the first-party genotype reader.

To reproduce in the configured Linux sanitizer environment:

```sh
cmake --build build/Sanitizer --target gcta
env LD_PRELOAD="$(gcc -print-file-name=libasan.so.8)" \
    ASAN_OPTIONS='detect_leaks=1:halt_on_error=1' \
    build/Sanitizer/gcta \
    data freq \
    --bfile tests/data/gcta_legacy/toy \
    --out /tmp/gcta-pgenreader-leak \
    --threads 1
```

The analysis itself completes, after which LeakSanitizer reports
`64 byte(s) leaked in 1 allocation(s)` with `PgenReader::Load()` in the
allocation stack.

### K48: libomp registration retry leak

Excluded on 2026-12-25: the allocation is the OpenMP runtime's,
not GCTA's, and no change in this tree can free it.

The macOS `leaks` tool reports `1 leak for 640 total leaked bytes` for one
gcta process, with `__kmp_str_format` under `__kmp_register_library_startup`
in the allocation stack, reached from the first OpenMP call of the process
(`cli::RuntimeScope`). The 640 bytes are the size class of a 512-byte buffer.

libomp registers itself in `/tmp/__KMP_REGISTERED_LIB_<pid>` and removes the
file when `__kmp_unregister_library` runs at exit. A process that dies before
then leaves the file behind: on macOS every unit-test executable that ends
through `abort()`, `_exit()` or `std::terminate()` after initializing OpenMP,
about 16 per `ctest` run. The next process that gets the same pid finds the
stale registration, decides that the other copy of the runtime is dead, unlinks
the file and registers again. The second round of the loop in
`__kmp_register_library_startup` overwrites its global
`temp_reg_status_file_name`, the string it formatted with `__kmp_str_format`
for the first round, without freeing it. Process ids on macOS run up to 99998
before they wrap around, so each stale file is hit again by about one process
per 100000 launches; one leak step of the gate checks about 100 gcta processes.

To reproduce on Apple Clang, give the process a stale registration file for
every pid it could get:

```sh
first=$(($(sh -c 'echo $$') + 1))
for pid in $(seq "${first}" "$((first + 400))"); do
    printf '0x5dead000000-cafe1234-libomp.dylib' > "/tmp/__KMP_REGISTERED_LIB_${pid}"
done
leaks -atExit -- build/Sanitizer-leaks/gcta ld matrix \
    --bfile tests/data/gcta_legacy/test --out /tmp/gcta-k48-probe --threads 1
for pid in $(seq "${first}" "$((first + 400))"); do
    rm -f "/tmp/__KMP_REGISTERED_LIB_${pid}"
done
```

`tests/leaks_wrapper.sh` therefore runs `leaks` with
`-exclude __kmp_str_format`. That is libomp's string formatter; GCTA code never
calls it (`nm -u build/Sanitizer-leaks/gcta` lists only the `__kmpc_*` and
`omp_*` entry points of the runtime), so the exclusion can only hide
allocations of the runtime itself. An excluded allocation is still counted in
the summary line, followed by `1 leak excluded (not printed)`, and `leaks`
exits 0. K14 is not affected: its allocation stack runs through
`PgenReader::Load()` and `Geno::read_geno_bed()`, not through
`__kmp_str_format`; with both leaks in one process `leaks` prints the K14
stack and exits 1.

A libomp update that renames `__kmp_str_format` makes the exclusion stop
matching. The gate then fails again on the first leak-checked process that
hits a stale file, with the renamed function in the stack, instead of passing
silently; update the exclusion and this entry together.

## Preserved legacy quirks

These are intentional for compatibility with the pinned reference binary.

- The shared loader keeps one region window per side, as the reference
  does, so a window named on one side never widens the other side's
  single-SNP spelling. The typed parsers still reject commands whose region
  windows use different kb values (`resolve_region_filters`,
  `src/cli/NextOptions.cpp`), where the reference applies each side's window
  and lets a later spelling override an earlier one within a side.
- Dead branches kept for byte-identical behavior: the fastGWA GRAMMAR-Gamma
  `Vg = 0.99 * Vp` fallback (`src/analysis/fastgwa/FastFAM.cpp`) because the
  instance option map always records `no_constrain`, and the non-BLAS
  `divide_parts` fallback in the GRM constructor
  (`src/analysis/grm/GRM.cpp`) because `GRM::set_construction_options` always
  sets `use_blas`.
- MCREML seeds its Monte Carlo vectors from
  `std::chrono::system_clock::now()` (`src/analysis/fastgwa/FastFAM.cpp`,
  `generate_random`), so a fixed `--seed` alone does not make two processes
  byte-identical. The Linux differential tests therefore preload
  `tests/platform/linux/system_clock_determinism.cpp`, which returns one fixed clock value.
  macOS pins the clock the same way, through `DYLD_INSERT_LIBRARIES`; only
  the byte comparison against the pinned Linux reference stays Linux-only.

## Platform caveats

- Target-gated ISA branches in `src/infra/arch/*.cpp` (selected through
  `infra/architecture.h` feature macros for targets other than the build host),
  Windows-only branches and the per-OS files under `src/infra/os/<os>/` of
  systems the host does not run are not compiled on a given host. `style.audit`
  checks macro and intrinsic placement but does not compile or statically audit
  unselected branches, and `gcta_axis_sources` catches only a missing file at
  configure time, not a stale identifier inside one. Stale names in
  platform-only branches were found by review after a rename; commit `44984f9`
  fixed one such regression.
- The macOS build previously used Accelerate's deprecated pre-13.3 CLAPACK
  and legacy CBLAS interface. It now compiles with `-DACCELERATE_NEW_LAPACK`
  (without `ACCELERATE_LAPACK_ILP64`), keeping LP64 `int` indexes
  (`numeric_backend::BlasIndex`) while targeting Apple's `$NEWLAPACK`
  CBLAS/LAPACK entry points with zero deprecation warnings.

## Recently fixed

- BMI2 compiler guard: `GCTA_ISA_X86_BMI2_DISPATCH` was enabled on every Linux
  x86 compiler although `bit_ops.cpp` requires GCC/Clang's `<x86intrin.h>`,
  `target("bmi2")` and `__builtin_cpu_supports`. The dispatch macro now also
  requires GCC or Clang; other compilers take the portable SWAR path. The
  supported GCC/Clang kernels and outputs are unchanged, and the non-GNU
  preprocessor path was checked explicitly.
- `data sum-geno-x` empty MAF result: `filter_maf` used Marker's generic
  `no SNP remains` error, so an empty filter exited 1 without a table while
  `freq-x` wrote a header-only file. The inclusive sum-geno-x filter now
  bypasses only that empty-result rejection and writes a header-only `.sum`
  with exit 0; other commands keep their empty-input errors and nonempty
  outputs are unchanged. `geno.sum_x` checks typed and Raw output at 1 and 4
  threads, while `geno.sum_x_maf` keeps the nonempty oracle checks.
- Raw `--grm <prefix> --grm-cutoff <x>` with write modifiers: the translator
  sent the invocation to streaming `grm cutoff`, which rejects `--grm-adj`,
  `--dc`, `--update-sex`, `--grm-gz` and `--mgrm*`. Pure cutoff keeps that
  route; cutoff with any of those modifiers now falls back to `grm write`.
  The reference exits 0 without artifacts for these no-`--make-grm`
  combinations, so producing the independently reference-pinned typed write
  artifacts is recorded as an intentional deviation in ADR 0003.
  `cli.legacy_translator`, `cli.typed_grm.operations` and
  `cli.typed_grm.operation_errors` pin the routes and the multi-GRM rejection.
- Bare Raw `--make-grm`, `--make-grm-d` and `--make-grm-xchr`: translation to
  plain `grm build` selected the older construction workflow instead of the
  reference's full-sample v2 builder. A hidden internal full-sample marker now
  selects v2 without adding a partition suffix; typed `--part 1 1` keeps its
  suffix. Gzip, inbred, F3, subpopulation, high-LD removal, dosage input and
  the six region filters keep their older-workflow route. The
  `bare_*_current` rows of `cli.typed_grm.v2_artifacts` compare current Raw
  with typed v2 and with the reference, and `cli.legacy_translator`/`cli.grm_cli`
  pin routing and help visibility.
- v2 X-chromosome GRM `--dc`: the runner overwrote the raw-compatible
  construction value with the unset `--xchr-dc` default, silently ignoring an
  explicit `--dc`. V2 now uses the typed alias when present and otherwise
  honors `--dc`; matching values compose and conflicting values are usage
  errors. The equal-variance default is unchanged. `cli.grm_cli` and
  `cli.typed_grm.v2_artifacts`/`v2_errors` pin typed/raw BGEN and PGEN
  behavior and the conflict.
- Coverage gate configuration and reporting: the default preset invocation
  dropped `CMAKE_ARGS`, but `cmake --preset coverage` already mapped
  `MKL_DIR`, `GCTA_LIBOMP_ROOT`, `GCTA_LEGACY_REFERENCE` and
  `GCTA_REQUIRE_REFERENCE` from the environment through `CMakePresets.json`, so
  only the manual-argument path (an explicit build directory) was affected: it
  forwarded just `MKL_DIR` and `GCTA_LEGACY_REFERENCE` and never
  `GCTA_REQUIRE_REFERENCE` or `GCTA_LIBOMP_ROOT`. Both paths now receive all
  four.
  `GCTA_ISA_POPCNT_CLONES` can be overridden by the compiler command line,
  and the GCC coverage build disables it so an unexecuted FMV default clone
  is not counted against the selected, fully covered body. gcovr also counted
  every template instantiation as a separate source-line record, which kept
  `SymmetricOperator.hpp` below its floor even after its validation branches
  were tested; `--merge-lines` now merges those records by source line.
- Bit interleave BMI2 path in `src/infra/arch/bit_ops.cpp`: two-definition
  `target("default")`/`target("bmi2")` multiversioning stops emitting an
  IFUNC resolver in a translation unit with no caller of the function, so
  moving it out of `Geno.cpp` in `8523060a` left the pdep clone dead and every
  call taking the SWAR path. `count_trailing_zeros64` carried two identical
  bodies. The interleave now selects between a `target("bmi2")` pdep kernel
  and SWAR through a function-local static pointer (`target_clones` compiles
  one body for every clone, where `_pdep_u64` fails the default clone's
  target check); the trailing-zero count is one function. On a BMI2 host
  calls reach the pdep kernel and forcing the SWAR pointer passes
  `bit_ops_test`; results are unchanged either way.
- `reml bivariate --cvblup` segfaulted: the bivariate workflow fits and
  predicts from the sparse stacked components and passes an empty dense
  component list, which the cross-validation step indexed in
  `reml_inversion::invert_v`. Cross-validated BLUPs were never available for
  the bivariate model (legacy disabled the option with a warning and the
  pinned reference segfaults), so the option is a usage error on the bivariate
  action now, exit 2 before the log opens, and `.indi.cvblp` stays a
  univariate artifact. `cli.reml_cli` and `cli.typed_reml.errors` cover the
  rejection; the univariate `--cvblup` differential is unchanged.
- `grm write`/`grm pca` with `--mgrm` and a keep, remove, cutoff, sex or
  adjustment step: `GRMWorkflow::merge_grms` kept the sample table in the
  coordinates of the first GRM while `grm_merge::merge` compacts the merged
  matrix to the common IDs, so those steps read the wrong rows (a non-prefix
  overlap gave wrong relationships and a zero diagonal past the matrix) and
  wrote them with exit 0. The table and the sex codes now move into the
  common-ID order after the merge. Two defects in `grm_merge::read_ids` went
  with it: an empty intersection was mistaken for "not initialised", so a
  later GRM brought back the IDs the earlier ones had excluded (three GRMs
  with nothing in common merged silently instead of failing), and duplicate
  IDs were only rejected in the first GRM of a list; every input is now
  checked and the table is filled from the first list only. The pinned
  reference shares the misindexing, so `cli.typed_grm.operations` checks its
  multi-GRM `write` row against the count-weighted oracle of the inputs;
  `grm.mgrm_write` and `error.mgrm_list` cover the fix (ADR 0003 records the
  deviation). REML and HE fall back to the phenotype order on an empty GRM
  intersection as before.
- `data sum-geno-x --maf/--max-maf`: two defects made every threshold below
  0.5 write an empty `.sum` with exit 0. `Geno::filter_maf` leaves
  `num_marker_freq_` at the number of SNPs kept, which `sum_geno_x` read as
  "every marker already summed" and returned before its first block; and
  `Geno::freq64_x` expanded the 64-sample male bitmap one 64-bit word per
  32-sample genotype word, so the males of the second genotype word were
  counted as females and more than 64 kept samples read past the bitmap (the
  mis-stride `90f7d8ab` had fixed in `sum_geno_x` only). The cursor is now
  reset after the filter and the bitmap is expanded per half word. Because the
  filter had never produced a table, its frequency had never been pinned: it
  now uses the `freq-x` definition (`freq64_x` counts a heterozygous male call
  as half an allele, where the formula ported from v1 counted one), so
  `data sum-geno-x --maf v` and `data freq-x --maf v` keep the same SNPs.
  `cli.typed_data.artifacts` pins its three typed filter rows against the
  `freq-x` formula and `geno.sum_x_maf` covers a 100-sample layout at 1 and 4
  threads. The pinned reference segfaults on the raw combinations, so no
  reference artifact changes.
- K47: `FastFAM::calculate_grammar` conditioned each marker with two nested MKL
  GEMV calls inside its OpenMP loop. The covariate GRAMMAR-Gamma path now
  decodes bounded batches (up to 64 columns and 8 MiB per buffer across
  threads), projects each batch with one GEMM, and computes `gtg` and `gt_vi_y`
  from the projected columns; `--save-bin` and no-covariate runs keep the
  per-marker loop. The batch loop uses dynamic chunks because equal static
  ranges made eight-thread runs slower than the per-marker loop (1.49 s vs
  1.39 s baseline on the large fixture). With
  `--est-vg HE` (the default REML grid search needs over ten minutes per run),
  medians of eleven interleaved load-model runs on 3925 samples, 16 covariates
  and 400000 markers (the 50000-marker fixture repeated eight times) fell from
  7.52 s to 5.24 s at one thread and 1.57 s to 1.39 s at eight, with CPU at
  eight threads falling from 10.96 s to 9.33 s and peak RSS rising from 122 MB
  to 127 MB at one thread and 140 MB at eight. On the original 50000 markers
  the association step fell from 0.94 s to 0.71 s at one thread and stayed
  0.24/0.25 s at eight, and the full typed `fastgwa mlm --qcovar ...
  --joint-covar` run was 74.5/73.7 s at one thread and 12.9/13.0 s at eight,
  where gamma tuning dominates. `.fastGWA` SHA-256 and the `--save-bin`
  `.bin`/`.snpinfo` bytes stayed identical. `workflow.fastgwa_mlm`,
  `analysis.fastgwa_matrix.grammar_features`, `analysis.fastgwa_oracle.mlm`
  and `cli.typed_fastgwa.artifacts`/`errors` pin it.
- K46: `sblup::estimate` scanned the full marker tail twice per column: once
  serially to reserve the sparse LD matrix and once in the ordered OpenMP fill,
  where `schedule(static)` left nearly all in-window work on the first thread.
  Genome-ordered input now uses one monotone two-pointer pass to build an
  exclusive `window_end` per marker and reserves/iterates only the in-window
  prefix; unsorted positions and recurring chromosomes keep the original
  full-tail predicate loops. On 100 samples, a 200000-marker fixture with
  2000 chromosomes of 100 dense in-window markers and a 100-kb window,
  medians of five interleaved runs after warmup with `OMP_DYNAMIC=FALSE` and
  `MKL_NUM_THREADS=threads` fell from 20.21 s to 1.76 s at one thread and
  9.88 s to 3.33 s at eight (peak RSS 1.47 GB both); on 50006 markers,
  22 chromosomes and 101-kb spacing with no in-window partner, 1.41 s fell
  to 0.18 s and 0.87 s to 0.33 s (peak RSS 90-91 MB both), with identical
  `.sblup.cojo` SHA-256 at both thread counts. Small dense windows keep the
  existing mutexed cache cost: five-run eight-thread medians were 1.80/1.49 s
  and 1.81/1.55 s on a 4000-marker, 2000-sample, single-chromosome,
  500-partner fixture and 2.05/2.11 s and 2.19/2.16 s on a 50006-marker,
  500-sample, 22-chromosome, 100-partner fixture (baseline/candidate), so
  wall stays within run-to-run variance while candidate CPU rises. `analysis.sblup`, `analysis.sblup.threads`,
  `analysis.cojo_matrix.sblup` and `cli.typed_cojo.artifacts`/`errors` pin it.
- K45: `project_loading::project` standardized one sample at a time and
  multiplied its genotype row by the loading matrix with an Eigen GEMV inside
  an OpenMP loop whose `ordered` clause had no ordered body. Projection now
  fills bounded sample blocks (at most 64 samples and 8 MiB per thread),
  performs one `gcta_linalg::gemm` per block into the preallocated `pcs`, and
  hoists the loop-invariant per-marker normalization divisor without changing
  the division. The block loop follows the global `--threads` OpenMP setting;
  each thread calls vendor BLAS inside `ScopedSingleThreadBlas`, which pins
  that thread's MKL work to one thread, so the fill no longer
  oversubscribes the cores. On 4096 samples, 65536
  markers and 20 PCs, medians of three runs after warmup with
  `MKL_NUM_THREADS=1` fell from 5.89 s to 4.53 s at one thread and 1.43 s to
  1.15 s at eight threads, and with the default MKL setting from 7.37 s to
  4.46 s and 1.31 s to 1.13 s; the `.proj.eigenvec` hash stayed identical and
  peak RSS moved from 212 MB to 212 MB at one thread and 212 MB to 223 MB at
  eight. `workflow.pca_loading_ref_allele`,
  `workflow.project_loading_allele_swap`, `error.project_loading_too_many`,
  `cli.typed_population_pc.artifacts` and `analysis.grm_modules` pin it.
- K44: `FastFAM::calculate_gwa` conditioned each marker with two nested MKL
  GEMV calls inside its OpenMP loop. The covariate LR path now decodes bounded
  batches (up to 64 columns and 8 MiB per buffer across threads), performs one
  GEMM projection per batch, and computes the statistics from the projected
  columns; `--save-bin` keeps the per-marker path because the GEMM rounds the
  raw double statistics differently. On 3925 samples, 50000 markers and 16
  covariates the typed `fastgwa lr --qcovar ... --joint-covar` run fell from
  0.78 s to 0.56 s at one thread and 0.25 s to 0.22 s at eight threads with an
  identical `.fastGWA` hash and peak RSS rising from 70 MB to 86 MB at eight
  threads; `workflow.fastgwa_lr`, `workflow.fastgwa_lr_nofilter`,
  `workflow.fastgwa_save_pheno`, `analysis.fastgwa_oracle.lr` and
  `cli.typed_fastgwa.artifacts` pin it.
- K43: `ld_score::compute_gram` used `gemm` only on CUDA and Metal, with a separate
  Eigen block product on CPU. All backends now use the same MatrixView and `gemm`
  Operator; `analysis.ld_score`, `analysis.ld_oracle.score` and the typed LD
  differential anchor the result.
- K42: `Geno::recode_func` formatted every sample value inside its ordered
  output region, so other threads consumed CPU while waiting to write. Each
  valid marker now builds its line independently, leaving only the output count
  and completed-line write in the ordered region; `.xmat` stays byte-identical.
- K41: the eager whole-row BED reader read and expanded one SNP at a time.
  `bed_file::read_snp_major` and `read_snp_major_indexed` now read a bounded
  4 MiB chunk of rows and expand the retained rows in parallel, keeping the
  per-sample subset path, skipped-row consumption and truncation semantics
  unchanged. On a 512 MiB fixture (8192 samples, 262144 SNPs) the reader fell
  from 0.676 s to 0.204 s at eight threads (0.662 s at one thread) and the
  indexed reader from 0.606 s to 0.169 s, adding 4 MiB of peak RSS;
  `analysis.bed_file` covers the chunk boundaries and partial chunks.
- K40: `bivariate_reml::invert_v` kept a CPU-only legacy Cholesky helper with a
  double buffer and two OpenMP copies beside the backend-neutral
  `gcta_linalg::cholesky_inverse` path used on CUDA. Both backends now use
  `cholesky_inverse` (float promoted to double as on CUDA), with the original
  matrix restored on Cholesky failure; the LU fallback is unchanged.
  `analysis.bivariate_reml`, `analysis.bivariate_reml.threads`,
  `analysis.reml_optimizer_edges` and the typed REML differentials anchor it
  (`src/analysis/reml/BivariateREML.cpp`).
- K39: `Geno::bgen2bed` combined ordered output with contiguous static chunks,
  so later chunks waited behind the first unfinished chunk and eight threads
  were slower than one. `schedule(static, 1)` now interleaves markers while
  preserving output order; the BGEN conversion artifacts stay byte-identical.
- K38: `ld_pruning::correlated_markers` shared one swap temporary between
  OpenMP workers. The loop now uses `std::swap`, preserving the output order;
  `analysis.ld_pruning_legacy` and a focused ThreadSanitizer reproduction
  verify the original path.
- K37: OpenMP flags reached only the targets that named them, so 31 project
  translation units with legacy `#pragma omp` loops in the `analysis` and
  `data` modules compiled them serially. `gcta_add_module` now links
  `OpenMP::OpenMP_CXX` for every module, the real `gcta_linalg_cuda` target
  links it for `LdWindowCuda.cpp`, and `build.openmp.audit` checks the compile
  database for OpenMP pragmas compiled without `-fopenmp`.
- K36: the fastGWA model container carried indeterminate bytes: the LR and
  `--load-inv` paths saved `variance_genetic`/`variance_residual`,
  `variance_residual_saved_` and `grammar_gamma_` without ever assigning
  them, and the header's padding was never cleared, so two saves of one LR
  model differed. The values now start at 0 (gamma at its neutral 1.0) and
  the header is value-initialized; two saves are byte-identical
  (`cli.typed_fastgwa.errors`). Model containers stay out of the reference
  comparison.
- K35 (including K20): fifteen writers opened their output without checking
  the stream and left no file behind with exit 0: the `.indi.blp` and
  `.indi.cvblp` writers, the five LD text writers, the five `--write-snpset`
  writers, `.optimalrho`, and the GLMM `.mdl.bin2` container. `ld matrix`
  ignored the failed flush at the end of a batch, and glibc then still lets
  `fclose` succeed, so `~LD` now checks `ferror` as well. Each failure ends
  the run with `cannot open the file [...] to write.` or `cannot write to
  the file [...]` (`cli.typed_ld.errors`, `cli.typed_reml.errors`,
  `cli.typed_bat.errors`, `cli.typed_fastgwa.errors`).
- K34: `acat` copied the gene name into a 20-byte stack buffer with `strcpy`
  although a field may hold 510 characters, and dereferenced the NULL of a
  failed output `fopen`. Both buffers now hold a full field and are filled
  with bounded copies; a failed output open exits with `error, open output
  file failed.` (`analysis.acat`, `error.acat_missing_input`). In the same
  class, `grm unify` computed its row offsets with `int` arithmetic
  (overflow above 46,340 samples) and `matrix_operations::inverse_llt` its
  flat index (above 46,340 rows); both use 64-bit arithmetic now, which no
  test exercises at that size.
- K33: `hapmap-distance` carried its own BIM reader with the stale-token
  loop of K28, indexed `hap_map` outside the table for the second and later
  markers of a chromosome without a map file, and read the rate at index -1
  for a marker before the first map entry. It now reads through
  `bim_file::read_token_bim`, fails with `no HAPMAP genetic map for
  chromosome <n>`, and gives the segment before the first map entry the
  first interval's rate (`workflow.hapmap_distance_edges`,
  `cli.typed_hapmap_distance.errors`; `src/analysis/population/GeneticDistance.cpp`).
- K32: `Pheno::read_check_mp_sample` stored `file_valids[i] = 1` after the
  sample-list comparison whatever the loop had found, so a later
  `--mbfile`/`--mpfile`/`--mbpfile` sample file in another order passed the
  consistency check and was read in the first file's order (the reference
  shares the defect). The flag now follows the comparison and the existing
  diagnostic (`GCTA requires all files with same sample information.`) ends
  the run; `cli.typed_fastgwa.errors` pins it (`src/data/individual/Pheno.cpp`).
- K31: `mbat::svd_decomposition` stepped its column cursor to -1 when the
  cumulative share was 1 or more (`rightCols(n + 1)` read before the
  eigenvector buffer) and read `eigenvalues[-1]` for a 1x1 matrix. The
  cursor now stays at the first column, and `--svd-gamma` is a usage
  error outside `(0.8, 1)` instead of reaching that path
  (`tests/mbat_test.cpp`, `cli.bat_cli`, `cli.typed_bat.errors`).
- K30: three defects in the GSMR/mtCOJO instrument handling. mtCOJO's
  fallback computed the rg-based `bxy` when GSMR had too few instruments
  and then overwrote it with the NaN GSMR estimate, so every conditional
  estimate in `.mtcojo.cma` was NaN on that path
  (`workflow.mtcojo_beta_shortfall` now checks the conditional formula
  against the logged estimate). GSMR's LD-score sample-overlap intercept
  indexed the per-pair regression results by the exposure instead of the
  pair, giving every further outcome of an exposure the first pair's value
  (log only: `rho_pheno` is not read by `gsmr_meta`;
  `workflow.gsmr_overlap_ldsc` compares the two-outcome run with the
  single-outcome runs). The HEIDI removed-ID cursor in `MTCOJO.cpp` read
  one `int` past the end of its list after the last removed ID.
- K29: `Geno::get_geno_double_bgen` and `Geno::get_geno_double_pgen` filled
  `GenoBufItem::missing_` with `resize(words, 0)` followed by `|=` only. The
  v2 GRM builder reuses one `GenoBufItem` per block slot (128 markers per
  block on CPU), so once a BGEN/PGEN input with missing calls spanned more
  than one block, each slot's mask was the union of every marker it had
  processed and `.grm.N.bin` (and the GRM values divided by it) undercounted.
  Both readers now clear the mask with `assign(words, 0)` per marker. The
  reference shares the defect; `check_multi_block_missing_grm` in
  `tests/regression/test_new_grm_cli.py` pins the exact pairwise non-missing
  counts of an 1,100-marker fixture against Python (`src/data/individual/Geno.cpp`).
- K28: both shared PLINK BIM readers (`bim_file::read_token_bim` and
  `read_multi_bimfiles`'s `read_single_bimfile`) read the chromosome with
  `operator>> int` inside `while (input)`. A non-numeric label such as `X`
  failed the extraction without setting eofbit, appended one stale-token
  record and dropped every later SNP with exit 0. Both now read the token as
  a string, validate it with `std::from_chars` and fail with exit 1 naming
  the file, the entry, the token and the numeric recoding. `Marker::read_bim`
  (the v2 path) already maps X/Y/XY/MT and is unchanged; short-row semantics
  stay as they were (`tests/bim_file_test.cpp`, `cli.typed_data.errors`).
- K27: bivariate REML applied `--grm-adj` and `--dc` only to the lower triangle
  of the GRM, while `bivariate_reml::fill_genetic_components` read both
  triangles, so V was asymmetric (the inversion used one triangle and the REML
  updates a mixture). Both manipulations now write both triangles. Univariate
  REML reads only the lower triangle (`grm_alignment::copy_matrix`) and
  `grm write` serialises only the lower triangle, so neither changes; the
  positional indexing of `dosage_compensate` stays as in the reference (K26).
  The reference shares the asymmetry, so the bivariate `filters_covar`
  differential drops `--grm-adj`/`--dc` and the typed results are pinned by
  `check_bivariate_adjustment_oracle` in `tests/regression/test_new_reml_cli.py`
  against the same GRM pre-adjusted in Python (`src/analysis/grm/GRMManipulation.cpp`,
  `tests/grm_modules_test.cpp`).
- K24: `analysis.fastgwa_matrix.vg_estimators` failed about once in 52 runs
  on macOS. MCREML seeds its Monte Carlo vectors from the wall clock (see the
  preserved quirks above), and `tests/platform/linux/system_clock_determinism.cpp` was built
  and preloaded on Linux only. The recorded cause was wrong: Apple's libc++
  does export `std::chrono::system_clock::now()` from `libc++.1.dylib`. A
  duplicate definition of that symbol is not enough under dyld's two-level
  namespace, but the shim's `__DATA,__interpose` entry is: the shim now also
  builds on macOS and the test drivers load it through
  `DYLD_INSERT_LIBRARIES` (`tests/CMakeLists.txt`,
  `tests/cmake/RegressionTests.cmake`).
- K25: the dosage branch of `genotype_matrix::standardize_dominance`
  accumulated each SNP's variance into `sd_snp` right after `resize`, so the
  dominance GRM of a dosage input (BGEN with `--dominance`) started from
  whatever the allocator returned; a probe on macOS read NaN from such a
  vector. The only caller passes an empty vector. The variance now starts
  from zero (`src/data/individual/GenotypeMatrix.cpp`,
  `tests/genotype_matrix_test.cpp`). BED input was never affected, and a
  20-command differential shows that the recorded runs had all received
  cleared memory, so no baseline moves.
- K19: `summary_file::remove_bad_snps` used `snp_indx > 0` after initialising
  the index to -9, so a reference SNP found at index 0 took the not-found
  branch and kept the study alleles, frequency and effect sign (the same defect
  K8 fixed in the MTCOJO copy). It now accepts every non-negative index. The
  pinned reference shares the defect, so `workflow.pcadjust_reference_index_zero`
  reverses the first BIM marker of the PC-adjust fixture and checks the aligned
  G/A alleles, frequency 0, flipped effect and the zero PC-adjusted effect of
  its monomorphic reference column, without a byte comparison;
  `tests/summary_file_test.cpp` covers the reference branch for both precisions.
- K15: the retired `--ld-step` option set an `ld_search_` field that no
  dispatch read. The file that defined it (`src/cli/LegacyLdOptions.cpp`) was
  deleted with the old raw-flag parser, and typed `gcta ld ...` rejects
  `--ld-step` as a usage error (`tests/ld_cli_test.cpp`,
  `tests/regression/test_new_ld_cli.py`). Raw mode differs: `LegacyTranslator`
  treats `--ld-step` as a global compatibility no-op, so a raw invocation
  accepts and ignores it (though it cannot launch an analysis by itself).
  Nothing is left to fix in typed `ld`.

- <a id="k23"></a>K23: the folded symmetric operator's panel products disagreed between
  thread configurations on macOS, and the macos+accelerate row compiles
  `HostFoldedBlas.cpp` for that reason. The macOS build defined no Eigen math
  backend at the time, so the products ran through Eigen's own blocked GEMM,
  which derives its k-panel size from the OpenMP thread count
  (`evaluateProductBlockingSizesHeuristic`: kc = 136 for vectorized double at
  one thread, 200 at more). A call with `num_threads(1)` also enters
  `parallelize_gemm`'s parallel session, which recomputes the blocking for
  three threads, while a call inside a wider region returns early at
  `omp_get_num_threads() > 1` with the default blocking, so the k = 256 sum
  splits differently. Reproduced deterministically at ff172af and on the
  current kernel built without `EIGEN_USE_BLAS` (n = 512: 4607 of 6656 doubles
  differ at ff172af, 4705 with the current kernel, at most 1.1e-12 per
  element, both within 8e-16 of the dense reference), so in every run that
  reproduces today the panel arithmetic is correct, the mismatch is a
  last-bit reordering, and it is neither intermittent nor specific to Apple
  Clang. Since 397178c defines
  `EIGEN_USE_BLAS` on macOS, every Eigen product goes to Accelerate, which is
  bit-reproducible: `HostFoldedEigen.cpp` and `HostFoldedBlas.cpp` produce
  bit-identical products (n = 512, 1024 and 1027 with 13 columns, 1, 4 and 10
  threads), so the row's choice no longer changes the numerics.
  `EIGEN_DONT_VECTORIZE` (constant kc) and `EIGEN_DONT_PARALLELIZE` (no
  parallel session) each removed the mismatch. The recorded "up to 22%"
  deviation was not reproduced; one historical run recorded 0.140151 for the
  single-thread comparison. Switching the row back is therefore a maintenance
  and performance choice, not a correctness one.

- K1, K5, K8, K10, K11, K12, K13: the analysis fix batch from December 2026
  (MCREML frequency storage, unchecked fastGWA output streams, MTCOJO
  reference index zero, dosage data with `--cojo-sblup`, PC adjustment of
  zero-variance markers, the simulation seed, and the all-negative mBAT
  eigensystem). Fixing K12 changes the simulation random stream: seeded runs
  now reproduce `.phen` byte-for-byte, and because the pinned reference
  ignores `--simu-seed`, the differential manifest compares only the `.par`
  parameter files for the three simulation scenarios.
- K2, K3, K4, K6, K7, K16, K17, K18: the data and CLI fix batch from
  December 2026 (v2 `--update-freq` column, empty imputation RSQ, short
  reference-allele lines, unified GRM paths and `join_path`, option-list EOF,
  and missing values for `--make-grm-alg` and `--test-covar`).
- `0c4d0e8`: out-of-bounds reads in GSMR (`conservativeResize` shrank the row
  space that `meta_snp_name_map_` still indexes), in bivariate HE (per-trait
  cursors advanced past the filtered keep lists), in MTCOJO (a pre-QC SNP
  count reused after filtering), in PC adjustment (genotype indices passed
  where include positions were expected), and a segfault on a BGEN index with
  zero variants (`num_marker` was never set).
- `44984f9`: stale identifiers in ARM-only and Windows-only branches after the
  local-variable rename.
