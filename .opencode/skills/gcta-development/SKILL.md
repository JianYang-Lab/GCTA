---
name: gcta-development
description: Use when changing or debugging GCTA C++ code, typed CLI commands, analyses, workflows, genotype data, linear algebra, builds, or tests; routes work to the repository's canonical development guidance.
---

# GCTA development

Use this skill as a navigation aid, not a second development guide. The
repository documentation is canonical; do not copy its command tables, build
instructions, naming rules, or API inventories into this file.

## Required reading

1. Read the [repository instructions](../../../AGENTS.md) and
   [development guide](../../../docs/development/dev.md).
2. Before changing code, read the [naming conventions](../../../docs/development/naming.md)
   and [known issues](../../../docs/development/known_issues.md).
3. For a typed-command change, also read the family's section of the
   [typed CLI family specifications](../../../docs/development/cli_specs.md).
   Check the specification against current source and tests; report any conflict
   instead of silently choosing between them.

The [documentation index](../../../docs/README.md) lists every page.

## Task map

| Task | Primary locations to inspect |
|---|---|
| Typed command or option | `src/main.cpp`, `src/cli/NextCli.cpp`, the family `*Cli.cpp`, the `*Runners.cpp` files and `src/cli/CliRuntime.cpp`, and the command's tests and ledgers |
| Analysis or workflow | The matching `src/analysis/<family>/` sources, `gcta_workflows`, and numerical or regression tests |
| Genotype or summary data | `src/data/individual/`, `src/data/summary/`, the matching format readers, and differential tests |
| Linear algebra | `src/linalg/`, its backend boundary, and numerical or thread-agreement tests |
| Build or packaging | The root composition file, `cmake/GCTA*.cmake`, and the owning `src/**/CMakeLists.txt` |
| Infrastructure | `src/infra/` and focused unit tests |

Paths in this table are relative to the repository root. The
[development guide](../../../docs/development/dev.md) explains the layer and
verification rules that apply to each location.

## Workflow

1. Identify the owning layer and read its callers before editing.
2. Make the smallest compatible change and update the relevant tests or
   machine-readable ledgers required by that area.
3. Run focused checks first, then the verification required by the development
   guide and repository instructions.
4. Keep this skill limited to navigation; put durable development knowledge in
   the canonical documentation instead.
