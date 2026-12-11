# GCTA development

Follow the [build guide](docs/build.md) for build, test and gate commands and the [contribution guide](CONTRIBUTING.md) for verification and commit policy.

Read the [development guide](docs/development/dev.md), [naming conventions](docs/development/naming.md) and [known issues](docs/development/known_issues.md) before changing code. Numerical work is governed by [ADR 0001](docs/adr/0001-layered-numerical-computation.md) and [ADR 0002](docs/adr/0002-runtime-linalg-backend-dispatch.md); command changes must follow the owning family in [ADR 0003](docs/adr/0003-typed-cli-family-specifications.md).

Pinned-reference differential scenarios must stay byte-identical; documented deviations use the independent oracles identified in ADR 0003, and invalid inputs get explicit errors. Follow the [reference policy and rebuild instructions](docs/development/dev.md#differential-reference-binary) rather than replacing the pinned binary.

## Third-party policy

Never touch `third_party/` or `cmake/CPM.cmake`. The one exception is a local Windows build, which may apply `third_party/plink_windows_clang.patch` to the plink-ng submodule; do not commit the patched submodule files.

Use the formatting and style-audit setup in the build guide and the rules in the naming guide.

Agent skill: `.opencode/skills/gcta-development/SKILL.md`.
