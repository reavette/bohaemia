# Bohaemia

Bohaemia is a research project on one-dimensional blood flow in compliant
arteries and wave intensity analysis. Development starts with the governing
equations and a Python reference solver. The verified cases will provide the
basis for a Rust library and command-line solver.

## Local development

Install [Task](https://task.dev/) and [uv](https://docs.astral.sh/uv/).
From the repository root, install the package and its locked development
dependencies, then run the checks.

```sh
task install
task check
```

Run `task lint` for Ruff, `task typecheck` for ty and `task test` for
pytest. Use `task format` to apply formatting. Run `task docs:build` to render
the site with strict validation or `task docs:serve` for a live preview.

`task check` includes branch coverage reporting and `task audit`. The audit
checks the locked runtime and development dependencies against a live advisory
service and needs network access.

Install `actionlint` on your path to check GitHub Actions workflows when the
repository contains them.

## Releases

When changes land on `main`, Release Please opens or updates a draft release PR
if there are changes to release. It uses Conventional Commits to update the
changelog and set the same version in `pyproject.toml`, `uv.lock`, and the
release manifest. The first release is `0.1.0`.

On the draft PR, select **Approve workflows to run** to start CI. Review the
changes and mark the PR ready when its checks pass. Squash-merge it when the
release is ready. Release Please then creates the `v<version>` tag and the
GitHub release.

Package publication is part of the Rust release milestone.
