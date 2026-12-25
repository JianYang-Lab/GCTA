# Runtime backend selection in `gcta::linalg` for optional CUDA execution

ADR 0001 placed `gcta::linalg` behind a link-time backend seam so CPU stayed
the default and an unsupported backend failed loudly. Shipping a single binary
that runs CPU by default (byte-identical to `GCTA_LEGACY_REFERENCE`) while
allowing users with an NVIDIA GPU to opt into CUDA per invocation requires
selecting the `gcta::linalg` backend at run time.

## Decisions

- **Runtime selection via `ExecutionContext`**: `gcta_linalg::ExecutionContext`
  carries `BackendKind backend = BackendKind::Cpu` and `int device_id = 0`
  alongside `num_threads`. CPU remains the default for every call site and CLI
  command so all legacy-pinned regression gates stay byte-identical.
- **No silent fallback**: `src/linalg/BackendDispatch.cpp` dispatches every
  operator entry point (`gemm`, `syrk_lower`, `make_symmetric`,
  `make_partitioned_grm_accumulator`, `cholesky_inverse`, `symmetric_eigen`,
  `compute_ld_window`) to `gcta_linalg::cpu::*`, `gcta_linalg::cuda::*`, or
  `gcta_linalg::metal::*`. The real CUDA backend runs BLAS products through
  cuBLAS and the dense solvers through cuSOLVER
  (`cusolverDnDpotrf`/`cusolverDnDpotri` for `cholesky_inverse`,
  `cusolverDnDsyevd` for `symmetric_eigen`). The Apple Metal/MPS backend
  (`GCTA_ENABLE_METAL`, default ON on macOS using built-in system frameworks)
  runs FP32 operators (`gemm<float>`, `syrk_lower<float>`,
  `make_symmetric<float>`, FP32 `PartitionedGrmAccumulator`,
  `compute_ld_window`) through `MPSMatrixMultiplication` on Unified Memory and
  fails loudly on FP64-only operators (Apple Metal GPUs have no native FP64).
  CMake always links CPU alongside each GPU backend or its stub
  (`src/linalg/backends/cuda/CudaStub.cpp`,
  `src/linalg/backends/metal/MetalStub.cpp`), with zero backend `#ifdef`s in
  shared code. Requesting `BackendKind::Cuda` or `BackendKind::Metal` in a
  build without it, on a host without a matching GPU device, or for an
  unsupported operator fails loudly with an explicit error.
  One host detour is logged instead of rejected: REML inverts V with Cholesky
  on the device, and a V that is not positive definite takes the LU sequence,
  which only the CPU implements (`reml_inversion::note_lu_fallback` writes a
  warning for every such inversion).
- **Precision policy**: strict IEEE FP32 CUDA math (`CUBLAS_PEDANTIC_MATH`,
  disabling TF32 and automatic precision reduction) applies to the FP32
  kernels, such as the dense and partitioned FP32 accumulation in `grm build`,
  sliding-window correlation in `ld matrix` (`compute_ld_window`) and the
  batched association scan in `mlma model` and `mlma loco`, so they satisfy the
  same numerical tolerances as the CPU operators. The FP64 operators
  (`cholesky_inverse`, `symmetric_eigen`) run in double precision on CUDA
  through cuSOLVER rather than a reduced precision path.
- **Validation**: Because GPU floating-point reduction order differs from host
  MKL, CUDA paths are validated by per-operator and workflow numerical
  tolerances rather than byte-identity against the CPU reference binary.
- **Device report**: `gcta_linalg::device_name(context)` validates the context
  like `require_backend`, so a build without that GPU backend fails through its
  stub in the same way and a negative or out-of-range `device_id` fails the same
  way. CUDA and Metal return the selected device's name; `cpu` returns an empty
  string because the processor is a host property and the operator layer never
  queries it. The operator layer never writes to the log; the typed CLI helper
  writes the one `Compute device:` line after `require_backend` succeeds,
  taking the processor name from `get_cpu_name()` in `infra` for CPU and
  `device_name` for GPUs.
- **Association scan**: `mlma model` and `mlma loco` carry the same
  `ExecutionContext`. `--device cpu` keeps the pinned per-marker
  `cblas_sgemv`/`cblas_sgemm` path byte-identical; a GPU backend copies `Vi`
  once as a column-major FP32 matrix and projects each marker sub-batch with
  one `gemm<float>`, then computes the same per-marker statistics on the host.

## Consequences

- Default CPU builds (`GCTA_ENABLE_CUDA=OFF`) carry zero CUDA Toolkit or driver
  dependencies.
- Operators ported to `gcta::linalg` automatically support both CPU and CUDA in
  a CUDA-enabled build without rebuilding a separate executable.
- Any operator or workflow not yet ported to `gcta::linalg` must reject
  `--device cuda` explicitly until ported.
- Commands that accept `--device` write one extra `Compute device:` information
  line to the terminal and the run's log after the device start check succeeds;
  result artifacts are unchanged.
