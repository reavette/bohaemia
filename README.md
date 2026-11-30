# Bohaemia

Bohaemia is a research project on one-dimensional blood flow in compliant
arteries and wave intensity analysis. Development starts with the governing
equations and a Python reference solver. The verified cases will provide the
basis for a Rust library and command-line solver.

## Local development

Bohaemia uses Python 3.15. From the repository root, use uv to install the
package and development tools, run the package test and build the
documentation.

```sh
uv sync --locked
uv run --locked pytest
uv run --locked zensical build
```

Open `site/index.html` to read the built chapter, or run
`uv run --locked zensical serve` for a live preview.
