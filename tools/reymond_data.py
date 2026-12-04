# ruff: noqa: INP001
"""Read the segment and terminal data transcribed from Reymond et al., Table 2."""

from csv import DictReader
from dataclasses import dataclass
from math import pi
from pathlib import Path

from bohaemia._validation import require_finite
from bohaemia.boundary_conditions.windkessel import WindkesselOutlet
from bohaemia.vessel.reymond import HolensteinHistory, ReymondWall

SOURCE = Path(__file__).resolve().parents[1] / 'assets' / 'reymond' / 'vessels.csv'
DENSITY = 1050.0
VISCOSITY = 0.004
MMHG = 133.322
ML = 1e-6
MM = 1e-3
REFERENCE_PRESSURE = 100 * MMHG
SEGMENTS = 103
TERMINALS = 47
MIN_PROXIMAL_FRACTION = 0.05
MAX_PROXIMAL_FRACTION = 0.4


@dataclass(frozen=True, slots=True)
class Segment:
    """Resolved geometry, wall coefficients and terminal data in SI."""

    identifier: int
    label: str
    length: float
    inlet_diameter: float
    outlet_diameter: float
    distensibility: float
    creep_coefficient: float
    terminal_resistance: float | None
    terminal_compliance: float | None

    def wall_at(self, position: float) -> ReymondWall:
        """Interpolate the taper linearly in diameter from inlet to outlet."""
        if not 0 <= position <= self.length:
            msg = f'position is outside segment {self.identifier}'
            raise ValueError(msg)
        diameter = self.inlet_diameter + position / self.length * (
            self.outlet_diameter - self.inlet_diameter
        )
        return ReymondWall(
            pi * (diameter / 2) ** 2,
            REFERENCE_PRESSURE,
            self.distensibility,
            DENSITY,
            self.creep_coefficient,
        )

    def characteristic_impedance(self) -> float:
        """Return the characteristic impedance at the reference outlet state."""
        wall = self.wall_at(self.length)
        area = wall.reference_area
        speed = wall.wave_speed(area, HolensteinHistory.equilibrium(area))
        return DENSITY * speed / area

    def outlet(self, *, distal_pressure: float = 0.0) -> WindkesselOutlet | None:
        """Split the total resistance within the paper's reported proximal fraction range."""
        resistance, compliance = self.terminal_resistance, self.terminal_compliance
        if resistance is None or compliance is None:
            return None
        proximal = min(
            MAX_PROXIMAL_FRACTION * resistance,
            max(MIN_PROXIMAL_FRACTION * resistance, self.characteristic_impedance()),
        )
        return WindkesselOutlet(proximal, resistance - proximal, compliance, distal_pressure)


def read_segments(source: Path = SOURCE) -> dict[int, Segment]:
    """Load the complete reference table and check the segment and outlet counts."""
    segments = {}
    with source.open(newline='', encoding='utf-8') as stream:
        for row in DictReader(stream):
            name = int(row['segment_id'])
            if name in segments:
                msg = f'duplicate Reymond segment {name}'
                raise ValueError(msg)
            resistance = row['terminal_resistance_mmhg_s_per_ml']
            compliance = row['terminal_compliance_x1e5_ml_per_mmhg']
            if bool(resistance) != bool(compliance):
                msg = f'segment {name} requires both terminal resistance and compliance'
                raise ValueError(msg)
            segment = Segment(
                name,
                row['label'],
                float(row['length_mm']) * MM,
                float(row['proximal_diameter_mm']) * MM,
                float(row['distal_diameter_mm']) * MM,
                float(row['distensibility_x1e3_per_mmhg']) * 1e-3 / MMHG,
                float(row['creep_coefficient']),
                float(resistance) * MMHG / ML if resistance else None,
                float(compliance) * 1e-5 * ML / MMHG if compliance else None,
            )
            require_finite(length=segment.length, positive=True)
            segment.wall_at(0)
            segment.wall_at(segment.length)
            segments[name] = segment
    if set(segments) != set(range(1, SEGMENTS + 1)):
        msg = 'Reymond Table 2 must contain segment identifiers 1 to 103'
        raise ValueError(msg)
    if sum(segment.terminal_resistance is not None for segment in segments.values()) != TERMINALS:
        msg = 'Reymond Table 2 must contain 47 terminal loads'
        raise ValueError(msg)
    return segments
