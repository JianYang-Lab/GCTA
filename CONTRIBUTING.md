# Contributing to GCTA

## Before you start

Read the [development guide](docs/development/dev.md), [naming conventions](docs/development/naming.md) and [known issues](docs/development/known_issues.md). Use the [build guide](docs/build.md) for prerequisites and all build, test and installation commands.

## Verification

Run relevant tests after every change and the complete coverage and sanitizer gates before every commit; the commands and platform tooling are in [Tests and gates](docs/build.md#tests-and-gates). Coverage floors, sanitizer exclusions and the differential-reference policy are defined in [Regression requirements](docs/development/dev.md#regression-requirements).

Run `cli.capability_ledger.audit` after changing a command or its machine-readable ledger. The style audit requires clang-format and ruff on `PATH`; do not treat an unregistered audit as a pass.

## Documentation updates

Keep each topic in one canonical document and link to it instead of copying its details.

- When a command or option changes, update its family in [ADR 0003](docs/adr/0003-typed-cli-family-specifications.md), the [CLI guide](docs/user/cli_guide.md) when user-facing syntax or migration guidance changes, and `tests/cli_capability_ledger.json` when its command or legacy-flag mapping changes.
- When a documented defect is fixed or a preserved quirk intentionally changes, update its record in [known issues](docs/development/known_issues.md).
- When architecture or numerical dispatch changes, update the applicable ADR and the [development guide](docs/development/dev.md) if its contribution policy or navigation changes.

## Coding style and scope

- Follow the [naming conventions](docs/development/naming.md); format C/C++ with clang-format and Python with ruff.
- Keep changes scoped to the task and include a *why* comment for non-obvious logic.
- Reuse the existing module, workflow, loader and analysis layers instead of adding parallel abstractions.
- Follow the repository's [third-party and CPM policy](AGENTS.md#third-party-policy); patched submodule files must not be committed.

## Commits and pull requests

- One logical change per commit, with the verification above completed before committing.
- Use Conventional Commits: `type(scope): imperative subject`, at most 72 characters; explain *what* and *why* for non-obvious changes.
- Stage specific files or use `git add -p`, review the staged diff, and never use a blind `git add -A`.
- Do not rewrite pushed history or amend pushed commits.
- In the pull request, state what changed, why, which commands ran and their results, and identify anything that could not be verified.
