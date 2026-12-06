# GCTA

GCTA is a command-line suite for statistical genetics, rebuilt around a layered numerical computation core (CLI → Workflow → Analysis → Operator → Backend/Kernel). This glossary fixes the layer vocabulary so statistical methods and their numerical building blocks are never conflated.

## Language

### Command layer

**Workflow**:
Orchestration of one CLI command: it brings together the data, an **Analysis**, and the output.
_Avoid_: pipeline, driver, runner, main flow

**Analysis**:
A statistical method and its control flow (for example REML or GRM construction), expressed as a sequence of **Operators**.
_Avoid_: module, routine, method, estimator

**Legacy Path**:
Behavior pinned byte-identical to the reference CLI; it exists only until the corresponding **Workflow** or **Analysis** is replaced and verified against it.
_Avoid_: old code, compat mode, v1 code

### Numerical core

**Operator**:
A backend-neutral numerical operation, including coarse solvers such as eigen-decomposition; it knows nothing about the platform that runs it.
_Avoid_: op, primitive, math routine

**Backend**:
A platform implementation family (CPU, CUDA) that supplies a **Kernel** for each **Operator** it supports.
_Avoid_: provider, device, implementation

**Kernel**:
The concrete implementation of one **Operator** within one **Backend**. The word is reserved for this role; a statistical routine is an **Analysis**, never a kernel.
_Avoid_: using kernel loosely for statistical routines, solver, impl
