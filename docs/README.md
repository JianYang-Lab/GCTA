# GCTA documentation

## User documentation

- [Typed CLI guide](user/cli_guide.md): the command tree, shared option slices, configuration files and the legacy-flag migration table.
- [Build GCTA](build/build.md): prerequisites, the Linux, macOS and Windows builds, the regression tests and installation.

## Development documentation

- [Development guide](development/dev.md): source layout, typed dispatch, build rules, platform-specific code and the verification gates.
- [Typed CLI family specifications](development/cli_specs.md): the contract of every command family (input rules, options and defaults, artifacts, exit codes, test anchors).
- [Naming conventions](development/naming.md): the identifier, member, loop and file rules enforced by `style.audit`.
- [Known issues](development/known_issues.md): documented defects, preserved legacy quirks and platform caveats.

## Decisions

- [ADR 0001: layered numerical computation](adr/0001-layered-numerical-computation.md): the CLI → Workflow → Analysis → Operator → Backend/Kernel layering of the numerical core.
- [ADR 0002: runtime linalg backend dispatch](adr/0002-runtime-linalg-backend-dispatch.md): runtime CPU/CUDA selection on `ExecutionContext` across cuBLAS and cuSOLVER with `GCTA_ENABLE_CUDA`, no silent fallback and strict IEEE FP32; it supersedes ADR 0001's link-time backend rule.

## Repository entry points

- [README.md](../README.md): project overview, compilation, the command line and the MCP server.
- [CONTRIBUTING.md](../CONTRIBUTING.md): build prerequisites, tests and gates, commit and pull-request rules.
- [AGENTS.md](../AGENTS.md): the short build and gate entry point.
- [GLOSSARY.md](../GLOSSARY.md): the layer vocabulary used by the ADR and the development guide.
