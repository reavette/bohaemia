# Wave intensity analysis

Wave intensity analysis uses simultaneous changes in pressure and axial
velocity at a fixed site to distinguish forward and backward wave activity.
Here, positive velocity points downstream. The analysis uses the
[characteristic directions](characteristics.md#eq-characteristic-paths)
of a subcritical elastic vessel
([Parker and Jones, 1990](references.md#parker-jones-1990)).

## Net and separated wave intensity

Let Δ<var>P</var> and Δ<var>U</var> be successive differences of pressure
and mean axial velocity sampled at the same site and times. The net
increment-based intensity is Δ<var>I</var><sub>PU</sub> =
Δ<var>P</var>Δ<var>U</var> in W/m². For a sampling interval Δ<var>t</var>,
division by Δ<var>t</var>² gives a rate-based estimate in W/(m²·s²).
Matched sampling and processing are needed when comparing traces.

For a small wave in an elastic vessel with local wave speed <var>c</var>
and density ρ, the forward and backward increments satisfy a signed
water-hammer relation. Combining that relation with the sums of the two
pressure and velocity components gives the separated pressure increments
and intensities
([Parker and Jones, 1990](references.md#parker-jones-1990)).

<div class="docs-equation">
  <div class="equation-row" id="eq-wi-water-hammer">
    <math display="block">
      <mi>Δ</mi><msub><mi>P</mi><mo>±</mo></msub><mo>=</mo><mo>±</mo><mi>ρ</mi><mi>c</mi><mi>Δ</mi><msub><mi>U</mi><mo>±</mo></msub>
    </math>
    <a class="equation-label" href="#eq-wi-water-hammer" aria-label="Equation 1">(1)</a>
  </div>
  <div class="equation-row" id="eq-wi-separate-pressure">
    <math display="block">
      <mi>Δ</mi><msub><mi>P</mi><mo>±</mo></msub><mo>=</mo>
      <mfrac><mrow><mi>Δ</mi><mi>P</mi><mo>±</mo><mi>ρ</mi><mi>c</mi><mi>Δ</mi><mi>U</mi></mrow><mn>2</mn></mfrac>
    </math>
    <a class="equation-label" href="#eq-wi-separate-pressure" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-wi-separate-pu">
    <math display="block">
      <mi>Δ</mi><msub><mi>I</mi><mrow><mi mathvariant="normal">PU</mi><mo>,</mo><mo>±</mo></mrow></msub><mo>=</mo>
      <mo>±</mo><mfrac><msup><mrow><mo>(</mo><mi>Δ</mi><mi>P</mi><mo>±</mo><mi>ρ</mi><mi>c</mi><mi>Δ</mi><mi>U</mi><mo>)</mo></mrow><mn>2</mn></msup><mrow><mn>4</mn><mi>ρ</mi><mi>c</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-wi-separate-pu" aria-label="Equation 3">(3)</a>
  </div>
</div>

Forward intensity is non-negative and backward intensity is non-positive.
Their sum is the net intensity. The sign of the separated pressure
increment distinguishes compression from expansion within either family.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 560 182" role="img" aria-labelledby="wave-types-title" aria-describedby="wave-types-desc">
    <title id="wave-types-title">Signs of the four wave types</title>
    <desc id="wave-types-desc">Forward compression increases pressure and velocity. Backward compression increases pressure and decreases velocity. Forward expansion decreases pressure and velocity. Backward expansion decreases pressure and increases velocity.</desc>
    <path class="schematic-guide" d="M22 56 H538 M22 113 H538 M164 21 V162 M351 21 V162" />
    <text class="characteristic-forward-tone" x="257" y="42" text-anchor="middle">Forward C+ →</text>
    <text class="characteristic-backward-tone" x="445" y="42" text-anchor="middle">← Backward C−</text>
    <text x="28" y="91">Compression</text>
    <text x="28" y="147">Expansion</text>
    <text x="257" y="91" text-anchor="middle">P ↑ · U ↑</text>
    <text x="445" y="91" text-anchor="middle">P ↑ · U ↓</text>
    <text x="257" y="147" text-anchor="middle">P ↓ · U ↓</text>
    <text x="445" y="147" text-anchor="middle">P ↓ · U ↑</text>
  </svg>
  <figcaption>Each entry gives the signs of the pressure and axial velocity increments for one separated wave.</figcaption>
</figure>

## Diameter–velocity analysis

For a circular lumen, the elastic pressure–area relation gives
Δ<var>P</var> ≈ 2ρ<var>c</var>² Δ<var>D</var>/<var>D</var> over a small
increment. With <var>c</var> and <var>D</var> treated as local values,
the corresponding water-hammer relation is given in
[Eq. (4)](#eq-wi-diameter-wave). The diameter-based net intensity
Δ<var>I</var><sub>DU</sub> = Δ<var>D</var>Δ<var>U</var> has units of
m²/s. Dividing by Δ<var>t</var>² gives m²/s³
([Feng and Khir, 2010](references.md#feng-khir-2010)).

<div class="docs-equation">
  <div class="equation-row" id="eq-wi-diameter-wave">
    <math display="block">
      <mi>Δ</mi><msub><mi>D</mi><mo>±</mo></msub><mo>=</mo><mo>±</mo>
      <mfrac><mi>D</mi><mrow><mn>2</mn><mi>c</mi></mrow></mfrac><mi>Δ</mi><msub><mi>U</mi><mo>±</mo></msub>
    </math>
    <a class="equation-label" href="#eq-wi-diameter-wave" aria-label="Equation 4">(4)</a>
  </div>
  <div class="equation-row" id="eq-wi-separate-du">
    <math display="block">
      <mi>Δ</mi><msub><mi>I</mi><mrow><mi mathvariant="normal">DU</mi><mo>,</mo><mo>±</mo></mrow></msub><mo>=</mo>
      <mo>±</mo><mfrac><mi>c</mi><mrow><mn>2</mn><mi>D</mi></mrow></mfrac>
      <msup><mrow><mo>(</mo><mi>Δ</mi><mi>D</mi><mo>±</mo><mfrac><mi>D</mi><mrow><mn>2</mn><mi>c</mi></mrow></mfrac><mi>Δ</mi><mi>U</mi><mo>)</mo></mrow><mn>2</mn></msup>
    </math>
    <a class="equation-label" href="#eq-wi-separate-du" aria-label="Equation 5">(5)</a>
  </div>
</div>

Within this local elastic approximation, multiplying diameter-based
intensity by 2ρ<var>c</var>²/<var>D</var> gives pressure-based intensity.
A nonlinear or rate-dependent wall changes the correspondence between
pressure and diameter over the recording
([Reavette et al., 2020, Eqs. 11–13](references.md#reavette-2020)).

## Local wave-speed estimates

The pressure–velocity loop fits pressure against velocity over an
early-systolic interval of predominantly forward propagation. Its slope
is ρ<var>c</var> under [Eq. (1)](#eq-wi-water-hammer).
The diameter–velocity method fits velocity against ln(<var>D</var>/<var>D</var><sub>0</sub>).
Its slope is 2<var>c</var> under the elastic relation in
[Eq. (4)](#eq-wi-diameter-wave)
([Khir et al., 2001](references.md#khir-et-al-2001) and
[Feng and Khir, 2010](references.md#feng-khir-2010)).

Both fits assume a local wave speed that is approximately constant
over the fitted interval and use time-aligned signals from the same site.
The pressure fit requires density. The log-diameter fit requires a
diameter signal that follows pressure according to the local elastic law.
A returning wave adds pressure and subtracts axial velocity when its
pressure rises. This changes both loop slopes. The bias depends on the
timing and sign of the reflected increment.

## Synthetic verification cases

The cases use ρ = 1,060 kg/m³, <var>c</var> = 6 m/s and
<var>D</var> = 0.020 m. The increments refer to one common sampling interval
of 5 ms. Both cases use Δ<var>P</var> = 636 Pa. The local elastic relation
then gives Δ<var>D</var> ≈ 0.000166667 m.

A forward compression has Δ<var>U</var> = +0.10 m/s. It gives forward
pressure-based intensity +63.6 W/m² and forward diameter-based intensity
approximately +1.66667 × 10⁻⁵ m²/s. Both backward components are zero.

A backward compression has Δ<var>U</var> = −0.10 m/s. It gives backward
pressure-based intensity −63.6 W/m² and backward diameter-based intensity
approximately −1.66667 × 10⁻⁵ m²/s. Both forward components are zero.

## Reflection in the fitting interval

The analytical probe combines a forward pulse with a delayed positive
pressure reflection. Pressure perturbation is scaled by ρ<var>c</var><sub>0</sub><var>U</var><sub>*</sub>,
velocity by <var>U</var><sub>*</sub>, and intensity rates by
ρ<var>c</var><sub>0</sub><var>U</var><sub>*</sub>²/<var>T</var>².
The time scale <var>T</var> defines τ = <var>t</var>/<var>T</var>.
Both pressure components have sine-squared profiles. The forward pulse
lasts 0.80 scaled time units with peak 1.00. The reflection lasts 0.48
units with peak 0.23.

In this linear elastic model, log-diameter scaled by
2<var>c</var><sub>0</sub>/<var>U</var><sub>*</sub> follows the same
trace as scaled pressure.

Both loop fits use samples every 0.005 scaled time units from τ = 0.05
to 0.30. The fitted speeds are shown relative to the true speed
<var>c</var><sub>0</sub>, which the model holds fixed. The lower plot
uses the true speed for separation, so the observed fit bias remains
distinct from the known wave components.

<figure class="pulse-experiment" data-wi-experiment>
  <div class="pulse-panel wi-panel">
    <div class="pulse-legend wi-legend">
      <span class="wi-pressure-key">Pressure / log-diameter</span>
      <span class="wi-velocity-key">Axial velocity</span>
      <span class="wi-fit-key">Fit interval</span>
    </div>
    <svg class="wi-diagram" viewBox="0 0 440 344" role="img" aria-labelledby="wi-diagram-title" aria-describedby="wi-diagram-desc">
      <title id="wi-diagram-title">Synchronised probe traces and wave intensity</title>
      <desc id="wi-diagram-desc">Pressure and velocity share the top plot. The lower plot shows net, forward and backward intensity. Both plots share the time axis. A shaded band identifies the early interval used to fit wave speed, and a vertical dotted line marks the reflection arrival.</desc>
      <rect class="wi-fit-band" x="75.67" y="33" width="73.33" height="120" />
      <path class="wi-grid" d="M61 53 H413 M61 93 H413 M61 133 H413 M61 185 H413 M61 232.6 H413 M61 280.2 H413" />
      <path class="pulse-axis" d="M61 33 V153 H413 M61 185 V304 H413" />
      <path class="wi-arrival" data-wi-arrival-line d="M219.4 33 V304" />
      <text x="61" y="20">Scaled probe traces</text>
      <text x="52" y="58" text-anchor="end">1.0</text>
      <text x="52" y="98" text-anchor="end">0.5</text>
      <text x="52" y="138" text-anchor="end">0</text>
      <path class="wi-pressure-line" data-wi-pressure-line d="M61.00 133.00 L66.87 132.51 L72.73 131.04 L78.60 128.64 L84.47 125.36 L90.33 121.28 L96.20 116.51 L102.07 111.16 L107.93 105.36 L113.80 99.26 L119.67 93.00 L125.53 86.74 L131.40 80.64 L137.27 74.84 L143.13 69.49 L149.00 64.72 L154.87 60.64 L160.73 57.36 L166.60 54.96 L172.47 53.49 L178.33 53.00 L184.20 53.49 L190.07 54.96 L195.93 57.36 L201.80 60.64 L207.67 64.72 L213.53 69.49 L219.40 74.84 L225.27 80.33 L231.13 85.51 L237.00 90.31 L242.87 94.66 L248.73 98.54 L254.60 101.96 L260.47 104.93 L266.33 107.48 L272.20 109.66 L278.07 111.47 L283.93 112.96 L289.80 114.11 L295.67 114.91 L301.53 115.83 L307.40 117.29 L313.27 119.20 L319.13 121.42 L325.00 123.80 L330.87 126.18 L336.73 128.40 L342.60 130.31 L348.47 131.77 L354.33 132.69 L360.20 133.00 L366.07 133.00 L371.93 133.00 L377.80 133.00 L383.67 133.00 L389.53 133.00 L395.40 133.00 L401.27 133.00 L407.13 133.00 L413.00 133.00" />
      <path class="wi-velocity-line" data-wi-velocity-line d="M61.00 133.00 L66.87 132.51 L72.73 131.04 L78.60 128.64 L84.47 125.36 L90.33 121.28 L96.20 116.51 L102.07 111.16 L107.93 105.36 L113.80 99.26 L119.67 93.00 L125.53 86.74 L131.40 80.64 L137.27 74.84 L143.13 69.49 L149.00 64.72 L154.87 60.64 L160.73 57.36 L166.60 54.96 L172.47 53.49 L178.33 53.00 L184.20 53.49 L190.07 54.96 L195.93 57.36 L201.80 60.64 L207.67 64.72 L213.53 69.49 L219.40 74.84 L225.27 80.95 L231.13 87.98 L237.00 95.69 L242.87 103.86 L248.73 112.18 L254.60 120.36 L260.47 128.09 L266.33 135.08 L272.20 141.07 L278.07 145.81 L283.93 149.13 L289.80 150.91 L295.67 151.09 L301.53 150.17 L307.40 148.71 L313.27 146.80 L319.13 144.58 L325.00 142.20 L330.87 139.82 L336.73 137.60 L342.60 135.69 L348.47 134.23 L354.33 133.31 L360.20 133.00 L366.07 133.00 L371.93 133.00 L377.80 133.00 L383.67 133.00 L389.53 133.00 L395.40 133.00 L401.27 133.00 L407.13 133.00 L413.00 133.00" />
      <text x="61" y="174">Scaled wave intensity</text>
      <text x="52" y="190" text-anchor="end">16</text>
      <text x="52" y="237" text-anchor="end">8</text>
      <text x="52" y="285" text-anchor="end">0</text>
      <text x="52" y="309" text-anchor="end">−4</text>
      <path class="pulse-forward" data-wi-forward-line d="M61.00 280.20 L66.87 277.95 L72.73 271.44 L78.60 261.29 L84.47 248.50 L90.33 234.32 L96.20 220.14 L102.07 207.36 L107.93 197.21 L113.80 190.69 L119.67 188.44 L125.53 190.69 L131.40 197.21 L137.27 207.36 L143.13 220.14 L149.00 234.32 L154.87 248.50 L160.73 261.29 L166.60 271.44 L172.47 277.95 L178.33 280.20 L184.20 277.95 L190.07 271.44 L195.93 261.29 L201.80 248.50 L207.67 234.32 L213.53 220.14 L219.40 207.36 L225.27 197.21 L231.13 190.69 L237.00 188.44 L242.87 190.69 L248.73 197.21 L254.60 207.36 L260.47 220.14 L266.33 234.32 L272.20 248.50 L278.07 261.29 L283.93 271.44 L289.80 277.95 L295.67 280.20 L301.53 280.20 L307.40 280.20 L313.27 280.20 L319.13 280.20 L325.00 280.20 L330.87 280.20 L336.73 280.20 L342.60 280.20 L348.47 280.20 L354.33 280.20 L360.20 280.20 L366.07 280.20 L371.93 280.20 L377.80 280.20 L383.67 280.20 L389.53 280.20 L395.40 280.20 L401.27 280.20 L407.13 280.20 L413.00 280.20" />
      <path class="pulse-backward" data-wi-backward-line d="M61.00 280.20 L66.87 280.20 L72.73 280.20 L78.60 280.20 L84.47 280.20 L90.33 280.20 L96.20 280.20 L102.07 280.20 L107.93 280.20 L113.80 280.20 L119.67 280.20 L125.53 280.20 L131.40 280.20 L137.27 280.20 L143.13 280.20 L149.00 280.20 L154.87 280.20 L160.73 280.20 L166.60 280.20 L172.47 280.20 L178.33 280.20 L184.20 280.20 L190.07 280.20 L195.93 280.20 L201.80 280.20 L207.67 280.20 L213.53 280.20 L219.40 280.20 L225.27 281.10 L231.13 283.57 L237.00 286.94 L242.87 290.31 L248.73 292.78 L254.60 293.68 L260.47 292.78 L266.33 290.31 L272.20 286.94 L278.07 283.57 L283.93 281.10 L289.80 280.20 L295.67 281.10 L301.53 283.57 L307.40 286.94 L313.27 290.31 L319.13 292.78 L325.00 293.68 L330.87 292.78 L336.73 290.31 L342.60 286.94 L348.47 283.57 L354.33 281.10 L360.20 280.20 L366.07 280.20 L371.93 280.20 L377.80 280.20 L383.67 280.20 L389.53 280.20 L395.40 280.20 L401.27 280.20 L407.13 280.20 L413.00 280.20" />
      <path class="wi-net-line" data-wi-net-line d="M61.00 280.20 L66.87 277.95 L72.73 271.44 L78.60 261.29 L84.47 248.50 L90.33 234.32 L96.20 220.14 L102.07 207.36 L107.93 197.21 L113.80 190.69 L119.67 188.44 L125.53 190.69 L131.40 197.21 L137.27 207.36 L143.13 220.14 L149.00 234.32 L154.87 248.50 L160.73 261.29 L166.60 271.44 L172.47 277.95 L178.33 280.20 L184.20 277.95 L190.07 271.44 L195.93 261.29 L201.80 248.50 L207.67 234.32 L213.53 220.14 L219.40 207.36 L225.27 198.11 L231.13 194.06 L237.00 195.19 L242.87 200.80 L248.73 209.79 L254.60 220.84 L260.47 232.72 L266.33 244.43 L272.20 255.24 L278.07 264.66 L283.93 272.34 L289.80 277.95 L295.67 281.10 L301.53 283.57 L307.40 286.94 L313.27 290.31 L319.13 292.78 L325.00 293.68 L330.87 292.78 L336.73 290.31 L342.60 286.94 L348.47 283.57 L354.33 281.10 L360.20 280.20 L366.07 280.20 L371.93 280.20 L377.80 280.20 L383.67 280.20 L389.53 280.20 L395.40 280.20 L401.27 280.20 L407.13 280.20 L413.00 280.20" />
      <text x="61" y="322" text-anchor="middle">0</text>
      <text x="149" y="322" text-anchor="middle">0.30</text>
      <text x="237" y="322" text-anchor="middle">0.60</text>
      <text x="325" y="322" text-anchor="middle">0.90</text>
      <text x="413" y="322" text-anchor="middle">1.20</text>
      <text x="237" y="339" text-anchor="middle">Scaled time τ</text>
    </svg>
    <div class="pulse-legend wi-legend wi-intensity-legend">
      <span class="pulse-forward-key">Forward</span>
      <span class="pulse-backward-key">Backward</span>
      <span class="wi-net-key">Net</span>
    </div>
    <div class="pulse-controls wi-controls" data-wi-controls hidden>
      <label class="pulse-time">
        <span>Reflection arrival <span class="pulse-value" data-wi-arrival-value>0.54</span></span>
        <input type="range" min="0.08" max="0.62" step="0.02" value="0.54" data-wi-arrival aria-label="Reflection arrival in scaled time" />
      </label>
    </div>
    <p class="wi-status" data-wi-status>The fit uses the forward wave only.</p>
    <dl class="characteristic-values wi-values">
      <div><dt>Pressure–velocity fit</dt><dd class="pulse-value" data-wi-pu>1.000</dd></div>
      <div><dt>Log-diameter–velocity fit</dt><dd class="pulse-value" data-wi-du>1.000</dd></div>
    </dl>
  </div>
  <figcaption>The dotted vertical line marks reflection arrival. A fitted speed of 1.000 equals the prescribed reference speed.</figcaption>
</figure>
