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

To prepare a release, run **Prepare release PR** from `main` in GitHub
Actions. The workflow needs a repository-scoped `RELEASE_PLEASE_TOKEN` secret
with write access to contents, issues and pull requests so the draft PR
triggers CI.

Release Please uses Conventional Commits to propose a changelog and matching
versions in the Python project, lockfile and release manifest. Review the
draft on GitHub and squash-merge it once its checks pass and the release is
ready.

This workflow prepares draft PRs only. The publishing workflow will tag the
merged release as `v<version>` and publish its artefacts once the Rust solver
is ready for release.
