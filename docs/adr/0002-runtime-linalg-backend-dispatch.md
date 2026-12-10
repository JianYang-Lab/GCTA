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
  operator entry point (`gemm`, `syrk_lower`, `make_symmetric`) to either
  `gcta_linalg::cpu::*` or `gcta_linalg::cuda::*`. CMake always links CPU and
  selects either the real CUDA backend (`GCTA_ENABLE_CUDA=ON`) or
  `src/linalg/backends/cuda/CudaStub.cpp` (`GCTA_ENABLE_CUDA=OFF`), with zero
  backend `#ifdef`s in shared code. Requesting `BackendKind::Cuda` in a
  CPU-only build, on a host without a matching CUDA device, or from a command
  path not yet ported to `gcta::linalg` fails loudly with an explicit error.
- **Strict IEEE FP32**: CUDA BLAS handles use `CUBLAS_PEDANTIC_MATH` (disabling
  TF32 / automatic precision reduction) so float operators satisfy the same
  numerical tolerances as CPU operators.
- **Validation**: Because GPU floating-point reduction order differs from host
  MKL, CUDA paths are validated by per-operator and workflow numerical
  tolerances rather than byte-identity against the CPU reference binary.

## Consequences

- Default CPU builds (`GCTA_ENABLE_CUDA=OFF`) carry zero CUDA Toolkit or driver
  dependencies.
- Operators ported to `gcta::linalg` automatically support both CPU and CUDA in
  a CUDA-enabled build without rebuilding a separate executable.
- Any operator or workflow not yet ported to `gcta::linalg` must reject
  `--device cuda` explicitly until ported.
