# Layer the numerical core: CLI → Workflow → Analysis → Operator → Backend/Kernel

The GCTA v2 rebuild must modernize numerical computation while keeping the typed CLI byte-identical to the pinned legacy reference binary. We place command execution and numerical work on a five-layer path — CLI → **Workflow** → **Analysis** → **Operator** → **Backend**/**Kernel** (see [Terminology](#terminology)) — with strict inward-only dependency direction for new layered numerical code, and we port legacy code incrementally rather than rewriting it wholesale.

## Terminology

These names are fixed so statistical methods and their numerical building blocks are never conflated; use them in code, reviews and documentation, and avoid the listed synonyms.

- **Workflow**: orchestration of one CLI command: it brings together the data, an **Analysis**, and the output. _Avoid_: pipeline, driver, runner, main flow.
- **Analysis**: a statistical method and its control flow (for example REML or GRM construction), expressed as a sequence of **Operators**. _Avoid_: module, routine, method, estimator.
- **Legacy Path**: behavior pinned byte-identical to the reference CLI; it exists only until the corresponding **Workflow** or **Analysis** is replaced and verified against it. _Avoid_: old code, compat mode, v1 code.
- **Operator**: a backend-neutral numerical operation, including coarse solvers such as eigen-decomposition; it knows nothing about the platform that runs it. _Avoid_: op, primitive, math routine.
- **Backend**: a platform implementation family (CPU, CUDA, Metal) that supplies a **Kernel** for each **Operator** it supports. _Avoid_: provider, device, implementation.
- **Kernel**: the concrete implementation of one **Operator** within one **Backend**. The word is reserved for this role; a statistical routine is an **Analysis**, never a kernel. _Avoid_: using kernel loosely for statistical routines, solver, impl.

## Layering overview

```text
+--------------------------------------------------------------+
| CLI                                                          |
| Routers, parsers, runtime setup                              |
+-------------------------------+------------------------------+
                                |
                                v
+--------------------------------------------------------------+    +----------------------------------+
| Workflow                                                     |<-->| Data / I/O                       |
| One command: data + Analysis + output                        |    | Readers, writers, output         |
+-------------------------------+------------------------------+    +----------------------------------+
                                |
                                v
+--------------------------------------------------------------+
| Analysis                                                     |
| REML, GRM, association methods                               |
+-------------------------------+------------------------------+
                                |
                                v
+--------------------------------------------------------------+
| Operator                                                     |
| GEMM, SYRK, eigendecomposition, solvers, LD window           |
+-------------------------------+------------------------------+
                                |  dispatch via ExecutionContext::backend
                                |  (no silent fallback)
                    +-----------+------------------------+-------------------------------+
                    |                                    |                               |
                    v                                    v                               v
+--------------------------------------+  +----------------------------+  +----------------------------+
| Backend: CPU (default)               |  | Backend: CUDA (optional)   |  | Backend: Metal (optional)  |
| - Intel MKL (Linux / Windows)        |  | - cuBLAS / cuSOLVER        |  | - Apple Metal / MPS        |
|   + OpenBLAS override (Linux x86)    |  | - FP32 & FP64 solvers      |  | - FP32 (Unified Memory)    |
| - Apple Accelerate (macOS, vecLib)   |  | (Linux / Windows)          |  | (macOS)                    |
+-------------------+------------------+  +--------------+-------------+  +--------------+-------------+
                    |                                    |                               |
                    +-------------------------------+----+-------------------------------+
                                                    |
                                                    v
+------------------------------------------------------------------------------------------------------+
| Kernel                                                                                               |
| Concrete Operator implementation (CPU BLAS/LAPACK + OpenMP / CUDA cuBLAS & cuSOLVER / Apple Metal)   |
+------------------------------------------------------------------------------------------------------+
```

For new layered numerical code, the vertical arrows show the only permitted call direction; nothing in that new numerical core calls upward. The horizontal arrow denotes data exchange with Workflow, not a numerical-core dependency. Data/I/O remains outside the numerical core, and Operators and Kernels see only in-memory numerical state.

The diagram and the inward-only rule describe the target layering for new numerical code, not every edge that exists in the current legacy tree. The tree still contains data<->analysis edges that the incremental port has not removed: `gcta_data` links `gcta_stat`, `analysis/grm/GRM.cpp` includes the `Geno`, `Marker` and `Pheno` data headers, and the legacy `GenotypeData`/`GenotypeGRM`/`GenotypeMKL`/`GenotypeSummary` sources under `src/data/individual` include analysis headers. Those edges are compatibility surface, and each port removes its own; they do not license new upward dependencies.

## Decisions

- **Dependency direction**: new layered numerical code calls only downward (CLI → Workflow → Analysis → Operator → Backend/Kernel). Nothing in that new numerical core reaches upward into Workflow or Analysis. The legacy data<->analysis edges listed above remain until their own port removes them; new code must not add more.
- **Data and I/O live outside the numerical core**: genotype/phenotype file reading, output writing, and formatting belong to the data and command layers, so Operators and Kernels see only in-memory numerical state.
- **Backend selection**: CPU is the default (Intel MKL on Linux/Windows with an optional Linux x86 OpenBLAS runtime override; Apple Accelerate on macOS); CUDA and Metal are optional Backends. There is no silent fallback — an Operator without a Kernel for the selected Backend fails explicitly. This record originally chose the backend at link time; [ADR 0002](0002-runtime-linalg-backend-dispatch.md) superseded that rule with runtime dispatch on `ExecutionContext`, so the two records are read together.
- **Addressing**: the code targets LP64; public interfaces use 64-bit indices. Narrowing to a Backend's 32-bit API happens only through checked conversion with explicit chunking and loud errors, never silent truncation.
- **Memory**: **Buffer** owns storage, **View** borrows from a Buffer, and **ExecutionContext** is created above the numerical core and passed down to Kernels; none of them call back upward.
- **Compatibility rule**: replacing a Legacy Path requires byte-identical output against the reference binary. Genuinely new implementations (not pinned to the reference CLI) are validated instead with per-operator tolerances.
- **Legacy BLAS/LAPACK/OpenMP**: old code may keep its direct calls until its Operator is ported; each port removes them. New direct BLAS/LAPACK calls belong in Backend, new OpenMP belongs only in Operator/Backend, and neither may be added to higher layers.
- **Specializing a legacy parallel loop**: a legacy OpenMP loop in the data or analysis layer may be split into mutually exclusive specialized paths of which one call executes exactly one. That keeps the parallel work the loop already had and is not new OpenMP, although the number of `#pragma omp` lines rises; work that the legacy loop did in serial stays serial there, and a port still removes the regions it replaces.

## Import order

Existing linear-algebra operators are imported first, then a typed GRM vertical slice proves the layering end to end, followed by the remaining GCTA analyses.

## Consequences

- Legacy and layered styles coexist during the transition; the cost is temporary duplication, the benefit is that every removal step is independently verified against the reference binary, which stays a permanent regression oracle.
- Backend selection with no silent fallback makes numeric behavior predictable but makes CUDA support a deliberate per-operator effort rather than an automatic win; ADR 0002 turns the selection into runtime dispatch with an explicit per-invocation opt-in.
- 64-bit public indices mean every backend call below the boundary pays a checked-conversion/chunking cost; a loud error is preferred over a silently wrong result on oversized data.
- Byte-identity gates slow down ports of the Legacy Path; per-operator tolerances keep new work unblocked where no reference output exists.

## Sources

- The imported linear-algebra code was provided under GPLv3-compatible authorization confirmed for this import by the user; no copyright owner is asserted or invented here.
