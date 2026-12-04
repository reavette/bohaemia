# ruff: noqa: INP001
"""Render shared-scale cardiac comparisons from completed study reports."""

import json
from argparse import ArgumentParser
from math import ceil, floor, log10
from pathlib import Path
from xml.sax.saxutils import escape

from tools.cardiac_benchmark import ML, MMHG

SERIES = {
    'tube': ('Single tube', '#aadbc6', ''),
    'adan56': ('ADAN56', '#f5a192', ''),
    'adan56_at_target_output': ('ADAN56 · matched output', '#bdacf0', '6 4'),
}
PANELS = (
    ('Pressure–volume loop', 'Ventricular volume (mL)', 'Ventricular pressure (mmHg)'),  # noqa: RUF001
    ('Aortic root pressure', 'Time within beat (ms)', 'Pressure (mmHg)'),
    ('Aortic root flow', 'Time within beat (ms)', 'Flow (mL/s)'),
)
TEXT_STYLE = {
    'title': (24, 700, '#f4f5f6'),
    'heading': (15, 700, '#eef0f3'),
    '': (12, 400, '#c4cbd3'),
}


def _scale(values: list[float]) -> list[float]:
    low, high = min(values), max(values)
    target = max(high - low, 1) / 4
    unit = 10 ** floor(log10(target))
    step = min(value * unit for value in (1, 2, 2.5, 5, 10) if value * unit >= target)
    return [i * step for i in range(floor(low / step), ceil(high / step) + 1)]


def _series(folder: Path) -> dict:
    all_traces = {}
    for report in sorted(folder.glob('*/comparison.json')):
        rows = json.loads(report.read_text())
        traces = {}
        for key in SERIES:
            if rows[key] is None:
                continue
            data = json.loads(Path(rows[key]['trace_file']).read_text())['result']
            samples = data['ventricles']['root']['samples']
            time = [(t - data['time_s'][0]) * 1000 for t in data['time_s']]
            traces[key] = (
                (
                    [row['volume_m3'] / ML for row in samples],
                    [row['pressure_pa'] / MMHG for row in samples],
                ),
                (time, [row['aortic_root_pressure_pa'] / MMHG for row in samples]),
                (time, [row['aortic_flow_m3_per_s'] / ML for row in samples]),
            )
        all_traces[report.parent.name] = traces
    return all_traces


def _text(x: float, y: float, label: str, *, style: str = '', anchor: str = 'start') -> str:
    size, weight, colour = TEXT_STYLE[style]
    return (
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Helvetica, Arial, sans-serif" '
        f'font-size="{size}" font-weight="{weight}" fill="{colour}">{escape(label)}</text>'
    )


def _panel(
    traces: dict, axes: list[list[float]], x: int, y: int, styles: dict = SERIES
) -> list[str]:
    left, top, width, height = 63, 42, 242, 153
    xticks, yticks = axes

    def sx(value: float) -> float:
        return left + width * (value - xticks[0]) / (xticks[-1] - xticks[0])

    def sy(value: float) -> float:
        return top + height * (yticks[-1] - value) / (yticks[-1] - yticks[0])

    result = [f'<g transform="translate({x} {y})">']
    for tick in yticks:
        ordinate = sy(tick)
        result.append(f'<path class="grid" d="M{left} {ordinate:g}h{width}"/>')
        result.append(_text(left - 8, ordinate + 4, f'{tick:g}', anchor='end'))
    for tick in xticks:
        abscissa = sx(tick)
        result.append(f'<path class="grid" d="M{abscissa:g} {top}v{height}"/>')
        result.append(_text(abscissa, top + height + 19, f'{tick:g}', anchor='middle'))
    for key, (horizontal, vertical) in traces.items():
        coordinates = ' '.join(
            f'{sx(i):.1f},{sy(j):.1f}' for i, j in zip(horizontal, vertical, strict=True)
        )
        _, colour, dash = styles[key]
        result.append(
            f'<polyline points="{coordinates}" stroke="{colour}" stroke-dasharray="{dash}"/>'
        )
    return [*result, '</g>']


def render(folder: Path) -> None:
    """Use identical axes across the contractility cases."""
    data = _series(folder)
    if not data:
        msg = f'No completed comparisons in {folder}'
        raise ValueError(msg)
    width, height = 1000, 120 + 270 * len(data)
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img">',
        '<title>Ventricular waveforms under two arterial loads</title>',
        '<style>.grid{stroke:#313944;fill:none}'
        'polyline{fill:none;stroke-width:2;stroke-linejoin:round}</style>',
        f'<rect width="{width}" height="{height}" rx="12" fill="#11151c"/>',
        _text(25, 39, 'Ventricular waveforms under two arterial loads', style='title'),
    ]
    for index, (key, (label, colour, dash)) in enumerate(SERIES.items()):
        if not any(key in traces for traces in data.values()):
            continue
        x = 25 + index * 210
        svg.append(
            f'<path d="M{x} 69h23" stroke="{colour}" stroke-width="2" stroke-dasharray="{dash}"/>'
        )
        svg.append(_text(x + 32, 73, label))
    for index, (title, horizontal, vertical) in enumerate(PANELS):
        values = [trace[index] for traces in data.values() for trace in traces.values()]
        axes = [_scale([point for pair in values for point in pair[axis]]) for axis in range(2)]
        x = 12 + index * 329
        svg.append(_text(x + 62, 109, title, style='heading'))
        for row, (name, traces) in enumerate(data.items()):
            y = 126 + row * 270
            if index == 0:
                label = 'Higher contractility' if name == 'normal' else 'Reduced contractility'
                svg.append(_text(x + 13, y + 15, label, style='heading'))
            svg.append(_text(x + 63, y + 33, vertical))
            svg.extend(_panel({key: trace[index] for key, trace in traces.items()}, axes, x, y))
            svg.append(_text(x + 184, y + 235, horizontal, anchor='middle'))
    (folder / 'waveforms.svg').write_text('\n'.join([*svg, '</svg>']) + '\n')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    render(parser.parse_args().folder)
