# ruff: noqa: INP001
"""Render the matched-outlet pulse from the Elastic Pulse reference case."""

from __future__ import annotations

import json
from dataclasses import dataclass
from math import pi, sin, sqrt
from pathlib import Path
from typing import TYPE_CHECKING

from manim import (
    DashedLine,
    Dot,
    Line,
    Polygon,
    RoundedRectangle,
    Scene,
    Text,
    ValueTracker,
    VGroup,
    VMobject,
    always_redraw,
    linear,
)

if TYPE_CHECKING:
    from collections.abc import Callable

REFERENCE = json.loads(
    (Path(__file__).resolve().parents[1] / 'assets/pulse-reference.json').read_text(
        encoding='utf-8',
    ),
)
TUBE = REFERENCE['tube']
PULSE_DURATION = REFERENCE['experiment']['pulseDuration']
TRACER = REFERENCE['experiment']['tracer']
AMPLITUDE = TUBE['peakPressure'] / (TUBE['density'] * TUBE['waveSpeed'] ** 2)
LENGTH_MM = TUBE['length'] * 1000
TRANSIT_MS = LENGTH_MM / TUBE['waveSpeed']
WALL_SCALE = 40

BACKGROUND = '#101113'
PANEL = '#181a1e'
LUMEN = '#252b34'
LINE = '#3d444f'
MUTED = '#a9b1bd'
SILVER = '#e7ebf2'
FORWARD = '#f6a291'
PARTICLE = '#f3666f'
LEFT, RIGHT = -5.9, 5.9
CENTRE, RADIUS = 0.05, 0.49
PRESSURE_BASE, PRESSURE_HEIGHT = 1.10, 0.85
WINDOW = 0.17
SAMPLES = 160


def pressure(phase: float) -> float:
    """Return incident pressure normalised by its peak."""
    if 0 < phase < PULSE_DURATION:
        return sin(pi * phase / PULSE_DURATION) ** 2
    return 0.0


def displacement(position: float, time: float) -> float:
    """Integrate local axial velocity to first order in pulse amplitude."""
    phase = max(0.0, min(time - position, PULSE_DURATION))
    frequency = 2 * pi / PULSE_DURATION
    return AMPLITUDE * (phase - sin(frequency * phase) / frequency) / 2


def label(value: str, x: float, y: float, size: int, colour: str = SILVER) -> Text:
    """Place a left-aligned label at a fixed row height."""
    text = Text(value, font='DejaVu Sans', font_size=size, color=colour)
    return text.move_to((x + text.width / 2, y, 0))


def drawing(time: float, zoom: float) -> VGroup:
    """Draw the pressure and wall profiles in the current axial window."""
    first = (TRACER - WINDOW / 2) * (1 - zoom)
    last = (TRACER + WINDOW / 2) * (1 - zoom) + zoom

    def axial(position: float) -> float:
        return LEFT + (RIGHT - LEFT) * (position - first) / (last - first)

    def baseline(y: float) -> Line:
        return Line((LEFT, y, 0), (RIGHT, y, 0), color=LINE, stroke_width=1.5)

    samples = [first + (last - first) * index / SAMPLES for index in range(SAMPLES + 1)]
    values = [pressure(time - position) for position in samples]
    radii = [RADIUS * (1 + WALL_SCALE * (sqrt(1 + AMPLITUDE * value) - 1)) for value in values]
    walls = tuple(zip(samples, radii, strict=True))
    upper = [(axial(position), CENTRE + radius, 0) for position, radius in walls]
    lower = [(axial(position), CENTRE - radius, 0) for position, radius in reversed(walls)]
    vessel = Polygon(
        *upper,
        *lower,
        color=LINE,
        stroke_width=2,
        fill_color=LUMEN,
        fill_opacity=1,
    )
    curve = VMobject(color=FORWARD, stroke_width=3.5).set_points_as_corners(
        [
            (axial(position), PRESSURE_BASE + PRESSURE_HEIGHT * value, 0)
            for position, value in zip(samples, values, strict=True)
        ]
    )
    parts = VGroup(vessel, baseline(CENTRE), baseline(PRESSURE_BASE), baseline(-0.83), curve)

    for index in range(37):
        initial = (index + 0.5) / 37
        current = initial + displacement(initial, time)
        if first < current < last:
            y = CENTRE + (-0.22, 0.14, -0.07, 0.25)[index % 4]
            parts.add(Dot((axial(current), y, 0), radius=0.029, color=PARTICLE, fill_opacity=0.75))

    origin = axial(TRACER)
    marker = axial(TRACER + displacement(TRACER, time))
    parts.add(
        DashedLine((origin, -0.82, 0), (origin, CENTRE + 0.40, 0), color=MUTED, stroke_width=1.7),
        Dot((marker, CENTRE, 0), radius=0.09, color=SILVER, stroke_color=PANEL, stroke_width=2.5),
    )
    if first <= time <= last:
        front = axial(time)
        parts.add(
            DashedLine(
                (front, CENTRE - RADIUS, 0),
                (front, PRESSURE_BASE, 0),
                color=FORWARD,
                stroke_width=2,
            ),
            Dot((front, PRESSURE_BASE, 0), radius=0.065, color=FORWARD),
        )
    return parts


@dataclass(slots=True)
class _ReadoutUpdater:
    value: Callable[[], str]
    make_label: Callable[[str], Text]
    displayed: str

    def __call__(self, item: Text) -> None:
        """Update the label when its formatted value changes."""
        latest = self.value()
        if latest != self.displayed:
            item.become(self.make_label(latest))
            self.displayed = latest


class ElasticPulse(Scene):
    """Follow one parcel, then show the wave crossing the reference tube."""

    def construct(self) -> None:
        """Animate the passage past the parcel and the subsequent wide view."""
        self.camera.background_color = BACKGROUND
        start = TRACER - WINDOW / 2 - 0.008
        time = ValueTracker(start)
        zoom = ValueTracker(0)
        subtitle = label('Local view · matched outlet', -6.22, 2.82, 24, MUTED)
        panel = RoundedRectangle(
            width=12.55,
            height=3.66,
            corner_radius=0.19,
            color=LINE,
            stroke_width=1.2,
            fill_color=PANEL,
            fill_opacity=1,
        ).move_to((0, 0.53, 0))

        def readout(measure: ValueTracker, x: float, y: float, *, parcel: bool = False) -> Text:
            def value() -> str:
                if parcel:
                    return f'{LENGTH_MM * displacement(TRACER, measure.get_value()):.2f} mm'
                return f'{LENGTH_MM * measure.get_value():.0f} mm'

            displayed = value()
            colour = SILVER if parcel else FORWARD

            def make_label(formatted: str) -> Text:
                return label(formatted, x, y, 33, colour)

            return make_label(displayed).add_updater(_ReadoutUpdater(value, make_label, displayed))

        legend_y = -1.05
        footer = f'Slowed playback  ·  Radial change enlarged {WALL_SCALE}-fold'
        self.add(
            label('Pressure wave and fluid motion', -6.22, 3.37, 38),
            subtitle,
            panel,
            always_redraw(lambda: drawing(time.get_value(), zoom.get_value())),
            Dot((-5.80, legend_y, 0), radius=0.067, color=FORWARD),
            label('Wavefront', -5.60, legend_y, 21, MUTED),
            Dot((-3.32, legend_y, 0), radius=0.067, color=SILVER),
            label('Marked parcel', -3.12, legend_y, 21, MUTED),
            DashedLine((-0.21, legend_y, 0), (0.09, legend_y, 0), color=MUTED, stroke_width=2),
            label('Initial parcel position', 0.24, legend_y, 21, MUTED),
            label('Wavefront travel', -5.90, -1.80, 23, MUTED),
            label('Parcel displacement', 0.24, -1.80, 23, MUTED),
            readout(time, -5.90, -2.38),
            readout(time, 0.24, -2.38, parcel=True),
            label(footer, -5.90, -3.35, 21, MUTED),
        )

        self.wait(0.8)
        self.play(time.animate.set_value(TRACER + PULSE_DURATION), run_time=4.1, rate_func=linear)
        self.play(zoom.animate.set_value(1), run_time=1.25)
        subtitle.become(label(f'Full tube · {LENGTH_MM:.0f} mm', -6.22, 2.82, 24, MUTED))
        self.play(time.animate.set_value(1), run_time=1.75, rate_func=linear)
        self.add(label(f'Wavefront at outlet after {TRANSIT_MS:.0f} ms', -5.90, -2.84, 21, MUTED))
        self.wait(2.5)
