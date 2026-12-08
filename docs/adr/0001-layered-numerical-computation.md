# Layer the numerical core: CLI → Workflow → Analysis → Operator → Backend/Kernel

The GCTA v2 rebuild must modernize numerical computation while keeping the typed CLI byte-identical to the pinned legacy reference binary. We place command execution and numerical work on a five-layer path — CLI → **Workflow** → **Analysis** → **Operator** → **Backend**/**Kernel** (see `GLOSSARY.md`) — with strict inward-only dependency direction for new code, and we port legacy code incrementally rather than rewriting it wholesale.

## Decisions

- **Dependency direction**: new code calls only downward (CLI → Workflow → Analysis → Operator → Backend/Kernel). Nothing in the numerical core reaches upward into Workflow or Analysis.
- **Data and I/O live outside the numerical core**: genotype/phenotype file reading, output writing, and formatting belong to the data and command layers, so Operators and Kernels see only in-memory numerical state.
- **Backend selection**: CPU is the default; backends are chosen at link time; CUDA is an optional Backend. There is no silent fallback — an Operator without a Kernel for the selected Backend fails explicitly at build or runtime.
- **Addressing**: the code targets LP64; public interfaces use 64-bit indices. Narrowing to a Backend's 32-bit API happens only through checked conversion with explicit chunking and loud errors, never silent truncation.
- **Memory**: **Buffer** owns storage, **View** borrows from a Buffer, and **ExecutionContext** is created above the numerical core and passed down to Kernels; none of them call back upward.
- **Compatibility rule**: replacing a Legacy Path requires byte-identical output against the reference binary. Genuinely new implementations (not pinned to the reference CLI) are validated instead with per-operator tolerances.
- **Legacy BLAS/LAPACK/OpenMP**: old code may keep its direct calls until its Operator is ported; each port removes them. New direct BLAS/LAPACK calls belong in Backend, new OpenMP belongs only in Operator/Backend, and neither may be added to higher layers.

## Import order

Existing linear-algebra code is imported first, then a typed GRM vertical slice proves the layering end to end, then the other GCTA analyses; fastGREML analyses are optional and come last.

## Consequences

- Legacy and layered styles coexist during the transition; the cost is temporary duplication, the benefit is that every removal step is independently verified against the reference binary, which stays a permanent regression oracle.
- Link-time selection with no silent fallback makes numeric behavior predictable but makes CUDA support a deliberate per-operator effort rather than an automatic win.
- 64-bit public indices mean every backend call below the boundary pays a checked-conversion/chunking cost; a loud error is preferred over a silently wrong result on oversized data.
- Byte-identity gates slow down ports of the Legacy Path; per-operator tolerances keep new work unblocked where no reference output exists.

## Sources

- fastGREML repository: https://github.com/kaiwk/fastgreml (upstream: https://github.com/JianYang-Lab/fastGREML)
- Imported source commit: 829b2d8348ed6c42b81118ec850b7e406cac19ed
- The code is imported under GPLv3-compatible authorization confirmed for this import by the user; no copyright owner is asserted or invented here.
