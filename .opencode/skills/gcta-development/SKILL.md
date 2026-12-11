---
name: gcta-development
description: Use when changing or debugging GCTA C++ code, typed CLI commands, analyses, workflows, genotype data, linear algebra, builds, or tests; routes work to the repository's canonical development guidance.
---

# GCTA development

Use this skill as a navigation aid, not a second development guide. Follow the links instead of copying command tables, build instructions, naming rules or API inventories.

## Required reading

1. Read the [repository instructions](../../../AGENTS.md) and [development guide](../../../docs/development/dev.md).
2. Before changing code, read the [naming conventions](../../../docs/development/naming.md) and [known issues](../../../docs/development/known_issues.md).
3. For a typed-command change, read the owning family in [ADR 0003](../../../docs/adr/0003-typed-cli-family-specifications.md), the [CLI guide](../../../docs/user/cli_guide.md) when user guidance is affected, and `tests/cli_capability_ledger.json`; run `ctest -R cli.capability_ledger.audit` after updating them.
4. For build or packaging work, use the [build guide](../../../docs/build.md). For numerical architecture, read [ADR 0001](../../../docs/adr/0001-layered-numerical-computation.md) and [ADR 0002](../../../docs/adr/0002-runtime-linalg-backend-dispatch.md).

Check documentation against current source and tests and report any conflict instead of silently choosing between them.

## Task map

| Task | Primary locations to inspect |
|---|---|
| Typed command or option | `src/main.cpp`, `src/cli/NextCli.cpp`, the family `*Cli.cpp`, the `*Runners.cpp` files, `src/cli/CliRuntime.cpp`, and the command's tests and capability ledger |
| Analysis or workflow | The matching `src/analysis/<family>/` sources, `gcta_workflows`, and numerical or regression tests |
| Genotype or summary data | `src/data/individual/`, `src/data/summary/`, the matching format readers, and differential tests |
| Linear algebra | `src/linalg/`, its backend boundary, and numerical or thread-agreement tests |
| Build or packaging | The root composition file, `cmake/GCTA*.cmake`, and the owning `src/**/CMakeLists.txt` |
| Infrastructure | `src/infra/` and focused unit tests |

Paths in this table are relative to the repository root.

## Workflow

1. Identify the owning layer and read its callers before editing.
2. Make the smallest compatible change and update the relevant documentation, tests and machine-readable ledgers.
3. Run focused checks first, then the verification required by the contribution guide and repository instructions.
4. Put durable knowledge in the canonical documentation instead of this skill.
