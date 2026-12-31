# ruff: noqa: INP001
"""Compare a Bohaemia beat with Reymond's published model outputs."""

import json
from bisect import bisect_right
from collections import defaultdict
from csv import DictReader
from math import isclose, sqrt
from statistics import fmean
from typing import TYPE_CHECKING, NamedTuple

from tools.adan56_cardiac_plot import _panel, _scale, _text
from tools.reymond_benchmark import ASSETS, ML, MMHG, PERIOD

if TYPE_CHECKING:
    from pathlib import Path

    from bohaemia.case.results import CaseResult

STYLES = {
    'bohaemia': ('Bohaemia', '#aadbc6', ''),
    'reymond': ('Reymond et al. (2009)', '#f5a192', '5 3'),
}
QUANTITIES = {
    'flow_ml_per_s': ('flow_m3_per_s', ML, 'Flow (mL/s)'),
    'pressure_mmhg': ('pressure_pa', MMHG, 'Pressure (mmHg)'),
}


class Waveform(NamedTuple):
    """One digitised model trace in the original plot units."""

    site: str
    quantity: str
    time: list[float]
    values: list[float]


def model_waveforms() -> dict[str, Waveform]:
    """Load the digitised lower panels and retain their published time origin."""
    groups = defaultdict(list)
    with (ASSETS / 'model-waveforms.csv').open(newline='', encoding='utf-8') as stream:
        for row in DictReader(stream):
            groups[row['figure_panel']].append(row)
    return {
        panel: Waveform(
            row[0]['site'],
            row[0]['quantity'],
            [float(point['time_s']) for point in row],
            [float(point['value']) for point in row],
        )
        for panel, row in groups.items()
    }


def _interpolate(time: list[float], values: list[float], point: float) -> float:
    if point >= time[-1]:
        return values[-1]
    right = bisect_right(time, point)
    left = right - 1
    fraction = (point - time[left]) / (time[right] - time[left])
    return (1 - fraction) * values[left] + fraction * values[right]


def _mean(values: list[float]) -> float:
    return (fmean(values) * len(values) - (values[0] + values[-1]) / 2) / (len(values) - 1)


def compare(
    directory: Path,
    result: CaseResult,
    *,
    periodic: bool,
    prescribed_site: str | None = None,
) -> dict[str, object]:
    """Compare the model traces without forcing a phase shift or refitting magnitudes."""
    waveform_reports = {}
    svg_panels = []
    samples = [time - result.time_s[0] for time in result.time_s]
    if not isclose(samples[-1], PERIOD, rel_tol=0.0, abs_tol=1e-12):
        msg = 'Reymond comparisons require a complete 0.8 s beat'
        raise ValueError(msg)
    reference = json.loads((ASSETS / 'reference.json').read_text(encoding='utf-8'))
    waveforms = {
        panel: waveform
        for panel, waveform in model_waveforms().items()
        if waveform.site != prescribed_site
    }
    for index, (panel, waveform) in enumerate(waveforms.items()):
        field, units, label = QUANTITIES[waveform.quantity]
        values = [getattr(row, field) / units for row in result.probes[waveform.site].samples]
        at_reference = [_interpolate(samples, values, time) for time in waveform.time]
        errors = [new - old for new, old in zip(at_reference, waveform.values, strict=True)]
        stats = [max(values), min(values), _mean(values)]
        table = 'flow_table_4_ml_per_s'
        if waveform.quantity == 'pressure_mmhg':
            stats.append(stats[0] - stats[1])
            table = 'pressure_table_5_mmhg'
        waveform_reports[panel] = {
            'site': waveform.site,
            'quantity': waveform.quantity,
            'root_mean_square_difference': sqrt(fmean(error**2 for error in errors)),
            'simulated_statistics': stats,
            'published_statistics': reference[table][waveform.site],
            'simulated_peak_time_s': samples[values.index(max(values))],
            'published_peak_time_s': waveform.time[waveform.values.index(max(waveform.values))],
        }
        x = 7 + index % 3 * 330
        y = 93 + index // 3 * 245
        title = waveform.site.replace('_', ' ').capitalize()
        svg_panels.extend(
            [
                _text(x + 62, y + 15, f'{title} · {panel}', style='heading'),
                _text(x + 62, y + 33, label),
                *_panel(
                    {
                        'bohaemia': ([1000 * time for time in samples], values),
                        'reymond': ([1000 * time for time in waveform.time], waveform.values),
                    },
                    [[0, 200, 400, 600, 800], _scale([*values, *waveform.values])],
                    x,
                    y,
                    STYLES,
                ),
                _text(x + 184, y + 234, 'Time within beat (ms)', anchor='middle'),
            ]
        )
    title = 'Reymond arterial waveforms' if periodic else 'Transient beat compared with Reymond'
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1080" role="img">',
        f'<title>{title}</title>',
        '<style>.grid{stroke:#313944;fill:none}polyline{fill:none;stroke-width:2;stroke-linejoin:round}</style>',
        '<rect width="1000" height="1080" rx="12" fill="#11151c"/>',
        _text(26, 39, title, style='title'),
    ]
    for index, (label, colour, dash) in enumerate(STYLES.values()):
        x = 26 + index * 138
        svg.extend(
            [
                f'<path d="M{x} 67h23" stroke="{colour}" stroke-width="2" '
                f'stroke-dasharray="{dash}"/>',
                _text(x + 31, 71, label),
            ]
        )
    (directory / 'waveforms.svg').write_text(
        '\n'.join([*svg, *svg_panels, '</svg>']) + '\n', encoding='utf-8'
    )
    return {'converged': periodic, 'waveforms': waveform_reports}
