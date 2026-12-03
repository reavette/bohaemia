# Verification and benchmarks

## Analytical and manufactured checks

[Verification cases](verification-cases.md) compare solver outputs with
known balances, analytical predictions or manufactured smooth solutions.
These cases isolate individual properties such as pulse transit,
constant-pressure equilibrium, wave attenuation and conservation. A
refinement study measures the changes between resolutions under controlled
settings.

## Published comparisons

- [ADAN56](adan56.md) compares pressure and flow against published
  finite-volume waveforms at 12 arterial sites. The mesh study reports
  successive-grid differences and agreement with the published traces as
  separate quantities.
- The [coupled cardiac benchmark](cardiac-benchmark.md) compares
  pressure–volume loops and proximal aortic waveform features for normal
  and reduced contractility. The reported model and fitting assumptions
  explain which quantities the comparison can assess.

## Regression fixtures

The stored ADAN56 and cardiac traces define repeatable Python regression
checks and provide reference data for the future Rust solver. Each
fixture is tied to a case and solver order. The
[reproduction recipes](reproduce-benchmarks.md) identify their inputs,
output files and Task commands. Versioned recipes and third-order
reference fixtures are tracked in [issue #95](https://github.com/reavette/bohaemia/issues/95).
