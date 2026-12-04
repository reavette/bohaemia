# Reymond arterial benchmark

The systemic arterial model of [Reymond et al. (2009)](references.md#reymond-et-al-2009)
couples a time-varying ventricular elastance to 103 arterial segments with
47 terminal beds. Its network retains the cerebral and coronary circulations.
The reconstruction follows Figure 2 and Table 2, with a heart rate of 75 beats
per minute and an isovolumic elastance curve digitised from Figure 1B.

## Constitutive law and transport

The elastic area follows the pressure dependence of the Langewouters
compliance. Transmural pressure is luminal pressure less external pressure.
The reference area is set at a transmural pressure of 100 mmHg. The assigned
external pressure in the intracranial vessels is 15 mmHg. Junctions preserve
volume flow and continuity of luminal static pressure.

The Holenstein creep kernel can be represented as a continuous integral over
relaxation rates. The spectral bounds are the reciprocals of the two published
time constants.

$$
K(t) = \frac{\exp(-t/\tau_2) - \exp(-t/\tau_1)}{t}
     = \int_{1/\tau_2}^{1/\tau_1} \exp(-\lambda t)\,\mathrm{d}\lambda. \tag{1}
$$

Bohaemia evaluates the convolution by Gauss quadrature in $\ln\lambda$ and
advances the exponential memory modes at the implicit Runge–Kutta stages.
The creep contribution is measured from the equilibrium reference area.

The previous beat supplies the Witzig–Womersley velocity profiles at the
faces and cell quadrature points. The profiles use the local radius at the mean
pressure of that beat. At each stage the solver adds the previous beat's
difference between the pulsatile and plug-profile momentum flux. The resulting
flux recovers the pulsatile momentum flux when the beats agree. The previous
beat also supplies the signed wall shear force.

## Terminal loads and coronary sensitivity

The terminal Windkessel preserves each total resistance in Table 2. At some
outlets the direct impedance calculation gives a proximal resistance outside
the range described in the paper. The reconstruction bounds the proximal
fraction to 0.05–0.40 and assigns the remainder to the distal resistance.

The paper gives the functional form of coronary modulation and a one-sixth
right ventricular scale. The study applies sensitivity amplitudes of 0%, 25%
and 50% to the left coronary coefficient changes, using the normalised ejecting
elastance curve in Figure 1B. Reduced compliance changes the pressure at a
given capacitor volume. The time integrator advances that volume through the
proximal and distal flow balance.

## Comparison

The study reports the maximum phase-by-phase change in pressure and flow
between successive beats. Each station's change is scaled by the largest
absolute value in the two beats so that a zero crossing in flow remains
well-defined. Periodicity requires both reported residuals to fall below 1%.
The sensitivity study compares two maximum cell widths at each coronary
amplitude. The smallest segments retain at least three cells.

The numerical comparison retains the original time axes and the plotted units.
The waveforms in Figures 4 and 5 and the statistics from Tables 4 and 5 remain
separate comparison targets. Where a measurement site has no precise axial
coordinate, the reconstruction samples the midpoint of the corresponding
arterial segment. The runner reports whether each output beat reached
periodicity and labels transient overlays accordingly.

See [Reproduce benchmarks](reproduce-benchmarks.md#reymond-arterial-network)
for the study command and output locations.
