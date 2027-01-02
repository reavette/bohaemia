# Changelog

## [0.0.8](https://github.com/reavette/bohaemia/compare/v0.0.7...v0.0.8) (2027-01-02)


### Features

* **benchmark:** publish third-order reference fixtures ([#133](https://github.com/reavette/bohaemia/issues/133)) ([23434ef](https://github.com/reavette/bohaemia/commit/23434ef2c84f9e4fb4b391f941a3f776a55fe87f)), closes [#95](https://github.com/reavette/bohaemia/issues/95)


### Bug Fixes

* **ci:** temporarily exempt the Pillow media advisory ([#135](https://github.com/reavette/bohaemia/issues/135)) ([f9ea992](https://github.com/reavette/bohaemia/commit/f9ea9921016bd8d50f501967708cc7b58f6974da)), closes [#134](https://github.com/reavette/bohaemia/issues/134)
* **solver:** enforce viscous energy dissipation ([#140](https://github.com/reavette/bohaemia/issues/140)) ([495310e](https://github.com/reavette/bohaemia/commit/495310e04453b58898df45b94817ebcea61f87ed)), closes [#92](https://github.com/reavette/bohaemia/issues/92)


### Documentation

* stylise the project name as BoHaemia ([#72](https://github.com/reavette/bohaemia/issues/72)) ([121ec18](https://github.com/reavette/bohaemia/commit/121ec18be643ccd3909e741906e2fccced6b5e42))

## [0.0.7](https://github.com/reavette/bohaemia/releases/tag/v0.0.7) (2026-12-04)

### Reymond arterial reconstruction

- Record the published Reymond arterial data, implement the required arterial physics and reconstruct the network and cardiac inputs. ([#110](https://github.com/reavette/bohaemia/pull/110), [#111](https://github.com/reavette/bohaemia/pull/111), [#112](https://github.com/reavette/bohaemia/pull/112))
- Run the reconstruction over repeated cardiac cycles and checkpoint complete beats with their diagnostics. ([#113](https://github.com/reavette/bohaemia/pull/113), [#116](https://github.com/reavette/bohaemia/pull/116))
- Correct connected characteristics, periodic phases and the reporting of filling and Windkessel capacitor laws. ([#114](https://github.com/reavette/bohaemia/pull/114), [#115](https://github.com/reavette/bohaemia/pull/115))

## [0.0.6](https://github.com/reavette/bohaemia/releases/tag/v0.0.6) (2026-12-04)

### Repeatable ADAN56 studies

- Run ADAN56 mesh and reference comparisons from JSON study recipes and compare ventricular inflow with the prescribed-flow case. ([#108](https://github.com/reavette/bohaemia/pull/108), [#109](https://github.com/reavette/bohaemia/pull/109))

## [0.0.5](https://github.com/reavette/bohaemia/releases/tag/v0.0.5) (2026-12-04)

### Third-order reference solver

- Add third-order integration with corrections for tapered-vessel pressure equilibrium, valve event timing and reconstructed-face CFL limits. ([#99](https://github.com/reavette/bohaemia/pull/99), [#100](https://github.com/reavette/bohaemia/pull/100), [#101](https://github.com/reavette/bohaemia/pull/101), [#102](https://github.com/reavette/bohaemia/pull/102))
- Report Windkessel and network volume balances. ([#103](https://github.com/reavette/bohaemia/pull/103))
- Split the theory and solver manuals, organise verification and benchmarks, and derive and illustrate the numerical methods. ([#104](https://github.com/reavette/bohaemia/pull/104), [#105](https://github.com/reavette/bohaemia/pull/105), [#106](https://github.com/reavette/bohaemia/pull/106), [#107](https://github.com/reavette/bohaemia/pull/107))

## [0.0.4](https://github.com/reavette/bohaemia/releases/tag/v0.0.4) (2026-12-04)

### Reproducible network cases and ADAN56

- Load versioned network cases, validate case and reference inputs with Pydantic and record synchronised network measurements. ([#83](https://github.com/reavette/bohaemia/pull/83), [#84](https://github.com/reavette/bohaemia/pull/84), [#85](https://github.com/reavette/bohaemia/pull/85), [#86](https://github.com/reavette/bohaemia/pull/86))
- Add the square-root elastic wall law and compare the reference solver with the published ADAN56 network. ([#87](https://github.com/reavette/bohaemia/pull/87), [#88](https://github.com/reavette/bohaemia/pull/88))

## [0.0.3](https://github.com/reavette/bohaemia/releases/tag/v0.0.3) (2026-12-04)

### Viscoelastic walls and ventricular inflow

- Estimate strain stiffening from vessel diameter and model Kelvin–Voigt wall viscosity. ([#77](https://github.com/reavette/bohaemia/pull/77), [#78](https://github.com/reavette/bohaemia/pull/78))
- Model the left ventricle as a lumped chamber, couple its valves to lumped and distributed arterial loads, and verify coupled cardiac waveforms. ([#79](https://github.com/reavette/bohaemia/pull/79), [#80](https://github.com/reavette/bohaemia/pull/80), [#81](https://github.com/reavette/bohaemia/pull/81), [#82](https://github.com/reavette/bohaemia/pull/82))

## [0.0.2](https://github.com/reavette/bohaemia/releases/tag/v0.0.2) (2026-12-04)

### Arterial networks

- Advance oriented vessel networks on a shared timestep and couple their endpoints through lossless bifurcations and three-element Windkessel outlets. ([#70](https://github.com/reavette/bohaemia/pull/70), [#71](https://github.com/reavette/bohaemia/pull/71), [#73](https://github.com/reavette/bohaemia/pull/73))
- Preserve pressure balance in tapered vessels, model distributed fluid friction and organise the Python package around solver responsibilities. ([#74](https://github.com/reavette/bohaemia/pull/74), [#75](https://github.com/reavette/bohaemia/pull/75), [#76](https://github.com/reavette/bohaemia/pull/76))

## [0.0.1](https://github.com/reavette/bohaemia/releases/tag/v0.0.1) (2026-12-04)

### First verified arterial pulse solver

- Set up the Python package, Task checks, CI and release automation. ([#46](https://github.com/reavette/bohaemia/pull/46), [#47](https://github.com/reavette/bohaemia/pull/47), [#48](https://github.com/reavette/bohaemia/pull/48), [#50](https://github.com/reavette/bohaemia/pull/50))
- Introduce the theory and visualisations for arterial waves, characteristic curves, inlets, bifurcations, Windkessel outlets, wall mechanics, wave intensity and ventricular inflow. ([#51](https://github.com/reavette/bohaemia/pull/51), [#52](https://github.com/reavette/bohaemia/pull/52), [#53](https://github.com/reavette/bohaemia/pull/53), [#54](https://github.com/reavette/bohaemia/pull/54), [#55](https://github.com/reavette/bohaemia/pull/55), [#57](https://github.com/reavette/bohaemia/pull/57), [#58](https://github.com/reavette/bohaemia/pull/58), [#59](https://github.com/reavette/bohaemia/pull/59), [#60](https://github.com/reavette/bohaemia/pull/60), [#61](https://github.com/reavette/bohaemia/pull/61), [#62](https://github.com/reavette/bohaemia/pull/62))
- Solve pulse propagation in a single elastic vessel with the exponential wave-speed wall law, characteristic inlet and outlet conditions and a conservative finite-volume update. Verify the pulse in a uniform tube. ([#63](https://github.com/reavette/bohaemia/pull/63), [#64](https://github.com/reavette/bohaemia/pull/64), [#65](https://github.com/reavette/bohaemia/pull/65), [#66](https://github.com/reavette/bohaemia/pull/66), [#67](https://github.com/reavette/bohaemia/pull/67), [#68](https://github.com/reavette/bohaemia/pull/68), [#69](https://github.com/reavette/bohaemia/pull/69))
