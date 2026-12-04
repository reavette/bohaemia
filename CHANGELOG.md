# Changelog

## 0.1.0 (2026-12-04)


### Features

* **benchmark:** reconstruct Reymond arterial network and cardiac input ([#112](https://github.com/reavette/bohaemia/issues/112)) ([ea684bb](https://github.com/reavette/bohaemia/commit/ea684bbbad6f232d0eb14b698b07f6a136d63435))
* **benchmark:** run periodic Reymond arterial reconstruction ([#113](https://github.com/reavette/bohaemia/issues/113)) ([779eb67](https://github.com/reavette/bohaemia/commit/779eb67cafe4c0bfe1d838ccc7a663e8321670ff))
* **benchmarks:** compare ventricular inflow on ADAN56 ([#109](https://github.com/reavette/bohaemia/issues/109)) ([503e98b](https://github.com/reavette/bohaemia/commit/503e98b431af385c1be19c2c7eacc64f85e8df72))
* **benchmarks:** record the Reymond arterial reference data ([#110](https://github.com/reavette/bohaemia/issues/110)) ([9b3f370](https://github.com/reavette/bohaemia/commit/9b3f370892a38e05c5650de088c8e018d0bf2c08))
* **benchmarks:** run ADAN56 studies from JSON recipes ([#108](https://github.com/reavette/bohaemia/issues/108)) ([e084a3e](https://github.com/reavette/bohaemia/commit/e084a3ea996edd38b635b2975b7fd1b328886c99))
* **case:** load versioned network cases ([#83](https://github.com/reavette/bohaemia/issues/83)) ([903d2a3](https://github.com/reavette/bohaemia/commit/903d2a389e5385273abc2e919f2bf4c94773c11f))
* **heart:** add a lumped left ventricular chamber ([#79](https://github.com/reavette/bohaemia/issues/79)) ([a77e076](https://github.com/reavette/bohaemia/commit/a77e076749178758a63c89a455f23ad1a6ec50ef))
* **heart:** couple valves to a lumped arterial load ([#80](https://github.com/reavette/bohaemia/issues/80)) ([67e78f3](https://github.com/reavette/bohaemia/commit/67e78f39ac920aad7ac2e605174e88c8716af713))
* **heart:** couple ventricular ejection to the aortic root ([#81](https://github.com/reavette/bohaemia/issues/81)) ([0db0ab9](https://github.com/reavette/bohaemia/commit/0db0ab9c5c7a020cbbcd2c62821397ee44c8a791))
* **results:** record synchronised network measurements ([#86](https://github.com/reavette/bohaemia/issues/86)) ([10b152c](https://github.com/reavette/bohaemia/commit/10b152ce11e02c165d2e5a0ce31d95539497fce2))
* **results:** report Windkessel and network volume balances ([#103](https://github.com/reavette/bohaemia/issues/103)) ([ed5a175](https://github.com/reavette/bohaemia/commit/ed5a175f64782fa271f835baf806916c0c7f9a72))
* **solver:** add distributed fluid friction ([#75](https://github.com/reavette/bohaemia/issues/75)) ([dc8682d](https://github.com/reavette/bohaemia/commit/dc8682dea82b6702640c4f268a4ce1b1ce0ad998))
* **solver:** add Reymond arterial physics components ([#111](https://github.com/reavette/bohaemia/issues/111)) ([7a96f42](https://github.com/reavette/bohaemia/commit/7a96f42c66763f153cf313af32abe7fdd11fd227))
* **solver:** add the conservative finite-volume operator ([#65](https://github.com/reavette/bohaemia/issues/65)) ([331dcae](https://github.com/reavette/bohaemia/commit/331dcae1968ccd18a70fb9820c622bd110f349cc))
* **solver:** add third-order reference integration ([#99](https://github.com/reavette/bohaemia/issues/99)) ([cef2bcc](https://github.com/reavette/bohaemia/commit/cef2bcc695d146b91d30737dfce87dbe4a25dd8e))
* **solver:** advance oriented vessel networks on a shared timestep ([#70](https://github.com/reavette/bohaemia/issues/70)) ([edd7b67](https://github.com/reavette/bohaemia/commit/edd7b673c872e3d5b9f6ad539cc25f42aade9005))
* **solver:** advance the elastic vessel with a CFL timestep ([#67](https://github.com/reavette/bohaemia/issues/67)) ([8d1477d](https://github.com/reavette/bohaemia/commit/8d1477d9f86f3ebe2381f2f6fc3578541030b354))
* **solver:** couple a three-element Windkessel outlet ([#73](https://github.com/reavette/bohaemia/issues/73)) ([377532c](https://github.com/reavette/bohaemia/commit/377532c00bd2690ff0e03cd2275e75ed36ce8e18))
* **solver:** couple vessels at lossless characteristic junctions ([#71](https://github.com/reavette/bohaemia/issues/71)) ([7146670](https://github.com/reavette/bohaemia/commit/71466706780b7a9b24e54f7ce296cd03381c06b6))
* **solver:** implement elastic characteristic relations ([#64](https://github.com/reavette/bohaemia/issues/64)) ([2c5a6af](https://github.com/reavette/bohaemia/commit/2c5a6afd82ac33d21ae331f4b0bc4f214a3b16c7))
* **solver:** implement the exponential wave-speed wall law ([#63](https://github.com/reavette/bohaemia/issues/63)) ([8515831](https://github.com/reavette/bohaemia/commit/85158317338fed4b119645b1a90a683b9725bd6e))
* **solver:** preserve pressure balance in tapered vessels ([#74](https://github.com/reavette/bohaemia/issues/74)) ([447b5aa](https://github.com/reavette/bohaemia/commit/447b5aae163181243f60e6e83b769b3c9ee76e00))
* **solver:** solve characteristic inlet and outlet conditions ([#68](https://github.com/reavette/bohaemia/issues/68)) ([62feee1](https://github.com/reavette/bohaemia/commit/62feee13e92233f9714f025406fa65de4f163789))
* **vessel:** add Kelvin-Voigt wall viscosity ([#78](https://github.com/reavette/bohaemia/issues/78)) ([06a11f9](https://github.com/reavette/bohaemia/commit/06a11f99acd8f22464db3a45ad13f24a4c9fc0f0))
* **vessel:** add the square-root elastic wall law ([#87](https://github.com/reavette/bohaemia/issues/87)) ([8188e44](https://github.com/reavette/bohaemia/commit/8188e4474d572ad9fc781828bdc0b505b73f3039))
* **vessel:** estimate strain stiffening from diameter ([#77](https://github.com/reavette/bohaemia/issues/77)) ([9fb23c8](https://github.com/reavette/bohaemia/commit/9fb23c8e408ef3678800b4dedb2f93926e896bfb))


### Bug Fixes

* **benchmark:** checkpoint complete Reymond beats ([#116](https://github.com/reavette/bohaemia/issues/116)) ([ac3f3f4](https://github.com/reavette/bohaemia/commit/ac3f3f40f144160427409a0a314c9b6ffa78f7df))
* **case:** report the integrated filling and capacitor laws ([#115](https://github.com/reavette/bohaemia/issues/115)) ([5abe65b](https://github.com/reavette/bohaemia/commit/5abe65b9881aa7e32bb445efaba1d9238ef0ed66))
* **solver:** enforce reconstructed-face CFL limits ([#102](https://github.com/reavette/bohaemia/issues/102)) ([817e5bb](https://github.com/reavette/bohaemia/commit/817e5bbdf9558fb0a9ec01dae9a6b8beae9d389e))
* **solver:** preserve connected characteristics and periodic phases ([#114](https://github.com/reavette/bohaemia/issues/114)) ([0d1510c](https://github.com/reavette/bohaemia/commit/0d1510c008cfa92760e86969d6591e1053b5d334))
* **solver:** preserve tapered-vessel pressure equilibrium ([#100](https://github.com/reavette/bohaemia/issues/100)) ([5675d80](https://github.com/reavette/bohaemia/commit/5675d806351a24d8efd574ef6cdd855cb083d4d2))
* **solver:** report valve switches at the located time ([#101](https://github.com/reavette/bohaemia/issues/101)) ([0c80b8e](https://github.com/reavette/bohaemia/commit/0c80b8e90dfb22e2f4a9fd6716aea4142d60e790))


### Documentation

* **analysis:** derive wave intensity and compare wave-speed fits ([#60](https://github.com/reavette/bohaemia/issues/60)) ([2ed855c](https://github.com/reavette/bohaemia/commit/2ed855cddb09406d627546795e21f805d042881d))
* animate wave travel and fluid displacement ([#62](https://github.com/reavette/bohaemia/issues/62)) ([f1ddd4f](https://github.com/reavette/bohaemia/commit/f1ddd4f2a9ad12e01a274a62210cae95d969eb26))
* **cardiac:** derive ventricular inflow and illustrate the cardiac cycle ([#61](https://github.com/reavette/bohaemia/issues/61)) ([3b263e7](https://github.com/reavette/bohaemia/commit/3b263e7f4e2876cdbcb238345732ad9e4161dc3d))
* derive the numerical methods and illustrate each chapter ([#107](https://github.com/reavette/bohaemia/issues/107)) ([eb311c2](https://github.com/reavette/bohaemia/commit/eb311c2de26a02433221cb9be9b1a52a0fac607b))
* explain the numerical methods ([#105](https://github.com/reavette/bohaemia/issues/105)) ([232a940](https://github.com/reavette/bohaemia/commit/232a940d7d9721b7d1af9e1a297856eeaf1ac568))
* **numerics:** add a full-tube space–time overview ([#53](https://github.com/reavette/bohaemia/issues/53)) ([b54b194](https://github.com/reavette/bohaemia/commit/b54b194df5a5847f2e5cd10a2d3c631cb8831498))
* **numerics:** derive arterial bifurcation coupling ([#54](https://github.com/reavette/bohaemia/issues/54)) ([e94f596](https://github.com/reavette/bohaemia/commit/e94f596f0e2a5d13b2f41cf84fa511fa9bb5dfbc))
* **numerics:** derive the prescribed-flow inlet ([#57](https://github.com/reavette/bohaemia/issues/57)) ([a4b9815](https://github.com/reavette/bohaemia/commit/a4b9815eed76975b5926dcffd04c5664b71df279))
* **numerics:** derive the three-element Windkessel outlet ([#55](https://github.com/reavette/bohaemia/issues/55)) ([6635ad2](https://github.com/reavette/bohaemia/commit/6635ad2df3d965f0f18e87c6f41c3e8d5d37a654))
* **numerics:** derive the viscoelastic wall law ([#59](https://github.com/reavette/bohaemia/issues/59)) ([ca9f4ac](https://github.com/reavette/bohaemia/commit/ca9f4ac7495600728efa76014878d2fdaba74113))
* **numerics:** visualise the method of characteristics ([#52](https://github.com/reavette/bohaemia/issues/52)) ([1c978ec](https://github.com/reavette/bohaemia/commit/1c978ecb6ac2a8dede59b16ea9305f46e94a2091))
* organise the overview and align wave diagrams ([#58](https://github.com/reavette/bohaemia/issues/58)) ([87eeb9f](https://github.com/reavette/bohaemia/commit/87eeb9fd7511e128154360a43ebbeec199b40c07))
* organise verification and benchmarks ([#106](https://github.com/reavette/bohaemia/issues/106)) ([2f15d12](https://github.com/reavette/bohaemia/commit/2f15d122d089235093e989e012547389532fe514))
* **physics:** explain an elastic arterial pulse ([#51](https://github.com/reavette/bohaemia/issues/51)) ([46bc3e9](https://github.com/reavette/bohaemia/commit/46bc3e9a26394c041c28dc07d610ddc0875c802b))
* split theory and solver documentation ([#104](https://github.com/reavette/bohaemia/issues/104)) ([b08f170](https://github.com/reavette/bohaemia/commit/b08f1703e23d26cd613156b89b11c60ae17d1554))
