---
hide:
  - toc
---

# Arterial haemodynamics

BoHaemia documents one-dimensional models of arterial pressure and flow.
The chapters derive wave propagation in elastic vessels and apply the
same relations at inlets, bifurcations and terminal outlets.

The analytical experiments isolate wave reflection, transmission and
volume storage under specified boundary conditions. They provide reference
cases for wave intensity analysis, which uses local pressure and velocity
changes to distinguish forward and backward wave contributions.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 580 202" role="img" aria-labelledby="overview-network-title" aria-describedby="overview-network-desc">
    <title id="overview-network-title">Arterial network schematic</title>
    <desc id="overview-network-desc">A parent vessel runs from the inlet to a bifurcation. The two daughter vessels end at terminal outlets. Red and blue arrows show the forward and backward directions along the parent vessel.</desc>
    <defs>
      <marker id="overview-forward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="9" refY="5" orient="auto">
        <path class="characteristic-forward-tone" d="M0 0 L10 5 L0 10 Z" />
      </marker>
      <marker id="overview-backward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="9" refY="5" orient="auto">
        <path class="characteristic-backward-tone" d="M0 0 L10 5 L0 10 Z" />
      </marker>
    </defs>
    <path class="schematic-vessel" d="M96 103 H307 Q330 103 355 89 L478 54 M307 103 Q330 103 355 117 L478 152" />
    <path class="schematic-guide" d="M307 52 V92 M490 54 H498 V152 H490" />
    <circle class="schematic-node" cx="96" cy="103" r="5" />
    <circle class="schematic-node" cx="307" cy="103" r="5" />
    <circle class="schematic-node" cx="478" cy="54" r="5" />
    <circle class="schematic-node" cx="478" cy="152" r="5" />
    <path class="pulse-forward" d="M110 74 H271" marker-end="url(#overview-forward-arrow)" />
    <path class="pulse-backward" d="M271 132 H110" marker-end="url(#overview-backward-arrow)" />
    <text x="63" y="109" text-anchor="middle">Inlet</text>
    <text x="307" y="39" text-anchor="middle">Bifurcation</text>
    <text x="533" y="98" text-anchor="middle">Terminal<tspan x="533" dy="22">outlets</tspan></text>
    <text class="characteristic-forward-tone" x="192" y="61" text-anchor="middle">Forward wave</text>
    <text class="characteristic-backward-tone" x="192" y="157" text-anchor="middle">Backward wave</text>
  </svg>
  <figcaption>The arrows mark the two directions in which pressure and flow waves carry information along the parent vessel.</figcaption>
</figure>

## Vessel mechanics { .overview-section }

- [Elastic pulse](elastic-pulse.md)

    Conservation laws, the elastic wall law and pulse reflection in a uniform tube.

- [Method of characteristics](characteristics.md)

    Riemann invariants and local state reconstruction in space and time.

- [Viscoelastic wall law](viscoelastic-wall.md)

    Strain-stiffening and rate-dependent pressure under prescribed distension.

- [Vessel taper](vessel-taper.md)

    Spatial variation of wall properties and the finite-volume pressure balance.

- [Fluid friction](fluid-friction.md)

    Wall shear and velocity decay from a cross-sectional flow profile.

- [Wave intensity](wave-intensity.md)

    Directional wave intensity and local wave-speed estimates from synchronised probe traces.

## Boundary conditions { .overview-section }

- [Prescribed inlet flow](inlet-flow.md)

    Inlet pressure in the presence of a returning wave and an imposed flow.

- [Ventricular inflow](ventricular-inflow.md)

    Chamber activation, valve coupling and the pressure–volume loop.

- [Windkessel outlet](windkessel.md)

    The instantaneous pressure drop and subsequent decay in a three-element outlet.

- [Arterial bifurcations](bifurcations.md)

    Pressure reflection and flow partition at a lossless junction.

[References](references.md)
