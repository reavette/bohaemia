# Reymond arterial model source data

`vessels.csv` records the 103 arterial segments and 47 terminal bed parameter pairs in Table 2 of Reymond et al. Values retain the paper's units and multipliers. Paired right and left segment numbers are expanded in the published order. A shared value in a paired row applies to both segments. [Reymond et al. (2009)](https://doi.org/10.1152/ajpheart.00037.2009)

Distensibility and diameter apply at a reference transmural pressure of 100 mmHg. The terminal resistance column gives the sum of the two Windkessel resistances. The paper derives the proximal term from the characteristic impedance at the outlet. Blank terminal fields indicate vessels that continue into a junction. Figure 2 provides the graph connectivity.

With the printed dimensions and distensibility, the direct impedance formula gives a proximal resistance greater than the tabulated total at some outlets. The conversion bounds the proximal fraction to the range of 0.05 to 0.4 reported after Eq. (14) and preserves the tabulated total. This bound is a reconstruction choice.

`reference.json` contains model outputs from Tables 4 and 5 for use as comparison data. The flow rows give the published systolic, diastolic and mean flow. The pressure rows give the published systolic, diastolic, mean and pulse pressure.

`topology.csv` follows the connections in Figure 2 and uses the segment identifiers from Table 2. A dedicated terminal node serves each of the 47 loads. The graph has 52 internal junctions and four independent cycles. The direction assigned to the anterior communicating and posterior communicating arteries defines the sign of their flow. The CSF pressure is 15 mmHg for the intracranial part of the graph. The exact extent of CSF exposure is reconstructed from the segment labels. The ophthalmic, vertebral and long internal carotid segments are treated as extracranial over their modelled length.

`elastance.csv` contains the centreline of the isovolumic trace from Figure 1B as dimensionless time and elastance. The case maps the apex to 340 ms, uses the reported extrema of 0.08 and 2.6 mmHg/ml and matches the endpoints at minimum elastance for the 0.8 s periodic beat. The venous filling reservoir is set to the reported end-diastolic pressure. The initial chamber volume is the corresponding diastolic equilibrium volume. No cardiac parameters are fitted to the comparison traces.

`model-waveforms.csv` samples the lower model plots in Figures 4 and 5 every 10 ms after calibrating each panel to its plotted scale. The phase origin is the start of each published curve. The figures and the tabulated statistics have independent rounding and can give slightly different extrema and means. The control case samples vessel midpoints at anatomical sites where the paper gives no exact axial coordinates.

The last three Figure 4A samples follow the baseline of the model curve. On the 1809-pixel-wide page raster, the trace centre is at row 587 in columns 676, 680 and 685. The annotation crosses the same columns near row 470. The axis places 0 and 500 mL/s at rows 586 and 445. The corrected trace integrates to a mean of 93.57 mL/s. Table 4 independently reports 96 mL/s.

The reference diameter defines the equilibrium area at 100 mmHg transmural pressure. The Holenstein quadrature therefore evolves the creep area relative to that reference state. A later model from the same group explicitly identifies the exponential difference divided by elapsed time as the convolution kernel. The time constants delimit a continuous spectrum of relaxation rates. [Aslanidou et al. (2016)](https://access.archive-ouverte.unige.ch/access/metadata/2447b76c-b59f-4a36-b80e-efb392ece4f6/download#page=7)

`task benchmark:reymond:control -- build/reymond/elastic.json` assembles the third-order elastic control with the digitised ventricle, static-pressure junctions, linear taper, steady parabolic wall shear and the solver's default convective momentum flux. It uses the geometry printed in Table 2.

`task benchmark:reymond` runs the wall-memory, Witzig–Womersley and coronary reconstruction at the mesh widths and sensitivity settings in `study.json`. The grey ejecting elastance trace in Figure 1B provides the coronary drive. The first beat initialises pulsatile forcing from the accepted phase samples for the next beat. Subsequent beats resume from the complete state, including the wall memory and the previous phase profiles.
