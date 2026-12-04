# Reymond arterial model source data

`vessels.csv` records the 103 arterial segments and 47 terminal bed parameter pairs in Table 2 of Reymond et al. Values retain the paper's units and multipliers. Paired right and left segment numbers are expanded in the published order. A shared value in a paired row applies to both segments. [Reymond et al. (2009)](https://doi.org/10.1152/ajpheart.00037.2009)

Distensibility and diameter apply at a reference transmural pressure of 100 mmHg. The terminal resistance column gives the sum of the two Windkessel resistances. The paper derives the proximal term from the characteristic impedance at the outlet. Blank terminal fields indicate vessels that continue into a junction. Figure 2 provides the graph connectivity.

With the printed dimensions and distensibility, the direct impedance formula gives a proximal resistance greater than the tabulated total at some outlets. The conversion bounds the proximal fraction to the range of 0.05 to 0.4 reported after Eq. (14) and preserves the tabulated total. This bound is a reconstruction choice.

`reference.json` contains model outputs from Tables 4 and 5 for use as comparison data. The flow rows give the published systolic, diastolic and mean flow. The pressure rows give the published systolic, diastolic, mean and pulse pressure.
