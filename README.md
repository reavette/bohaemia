# BoHaemia

BoHaemia is a research project on one-dimensional blood flow in compliant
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
pytest. The test tasks and CI use pytest-xdist with up to four workers. Use
`task test -- -n 0` for a serial run. Use `task format` to apply
formatting. Run `task docs:build` to render the site with strict validation.
Run `task docs:serve` to preview the site at [localhost:8001](http://localhost:8001).

`task check` includes branch coverage reporting and `task audit`. The audit
checks the locked runtime and development dependencies against a live advisory
service and needs network access.

Install `actionlint` on your path to check GitHub Actions workflows when the
repository contains them.

### Python package layout

- `bohaemia.vessel` contains vessel state, wall laws, fluid friction and characteristic relations.
- `bohaemia.heart` contains lumped chambers, valves and their coupling to an arterial load.
- `bohaemia.discretisation` contains grids, finite-volume fluxes and time integration for a single vessel.
- `bohaemia.boundary_conditions` contains prescribed inflow, terminal loads and junctions.
- `bohaemia.network` assembles vessels and boundary nodes and advances them on a shared time grid.
- `bohaemia.case` loads versioned JSON network cases.

Import public names from their owning modules. The inlet callable takes time
in seconds and returns signed volumetric flow in m³/s.

```python
from bohaemia.boundary_conditions import NetworkInlet


def inlet_flow(time: float) -> float:
    return 2e-5 if 0 <= time < 0.05 else 0.0


inlet = NetworkInlet(flow=inlet_flow)
```

### Solver documentation

The examples run a prescribed pulse through a tapered network and a ventricular
beat coupled to the aorta and a Windkessel outlet. The [solver guide](docs/solver.md)
covers running cases, configuring the network and interpreting the results.
The [theory manual](docs/theory.md) describes the models and their verification.

```sh
task case:run -- examples/prescribed-flow.json
task case:run -- examples/ventricular-inlet.json
```

### Documentation media

The documentation build uses the committed pulse film and poster. To rebuild
them, install FFmpeg and make DejaVu Sans available to your system. The
[Manim installation guide](https://docs.manim.community/en/stable/installation/uv.html)
lists the Cairo and Pango packages for each operating system.

```sh
task docs:render:pulse
```

## Releases

When changes land on `main`, Release Please opens or updates a release PR if
there are changes to release. The PR opens ready for review. Release Please
uses Conventional Commits to update the changelog and set the same version in
`pyproject.toml`, `uv.lock`, and the release manifest. The first release is
`0.1.0`.

On the release PR, select **Approve workflows to run** to start CI. Review the
changes. If the checks pass and the release is ready, squash-merge the PR.
Release Please then creates the `v<version>` tag and the GitHub release.

Package publication is part of the Rust release milestone.
