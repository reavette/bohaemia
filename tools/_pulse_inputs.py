# ruff: noqa: INP001
"""Read the pulse reference used by the renderer and numerical tests."""

from pathlib import Path

from pydantic import ConfigDict
from pydantic.alias_generators import to_camel

from bohaemia.case._json import StrictDocument, read_document


class PulseDocument(StrictDocument):
    """A pulse reference object with camel-case JSON keys."""

    model_config = ConfigDict(alias_generator=to_camel)


class Tube(PulseDocument):
    """Tube geometry, fluid density and wall parameters in SI."""

    length: float
    radius: float
    reference_pressure: float
    wave_speed: float
    density: float
    peak_pressure: float
    alpha: float
    gamma: float


class Experiment(PulseDocument):
    """Dimensionless positions and times for the pulse experiment."""

    probe: float
    tracer: float
    pulse_duration: float
    end_time: float


class Load(PulseDocument):
    """Analytical reflection for a terminal impedance ratio."""

    impedance_ratio: float
    reflected_peak_pa: float


class Analytical(PulseDocument):
    """Expected transit times and reflected pressure amplitudes."""

    outlet_transit_seconds: float
    probe_transit_seconds: float
    probe_return_seconds: float
    loads: list[Load]


class Tolerances(PulseDocument):
    """Tolerances for the pulse and volume balance verification."""

    peak_time_seconds: float
    incident_probe_peak_pa: float
    reflected_probe_peak_pa: float
    matched_reflection_pa: float
    volume_balance_cubic_metres: float


class Refinement(PulseDocument):
    """Spatial and temporal settings for the convergence checks."""

    impedance_ratio: float
    spatial_cell_counts: list[int]
    spatial_cfl: float
    temporal_cell_count: int
    temporal_cfl_numbers: list[float]


class Verification(PulseDocument):
    """Analytical targets and numerical settings for pulse verification."""

    peak_search_half_width_in_pulse_durations: float
    analytical: Analytical
    tolerances: Tolerances
    refinement: Refinement


class PulseReference(PulseDocument):
    """Parameters shared by the pulse renderer and verification tests."""

    tube: Tube
    experiment: Experiment
    verification: Verification


def read_pulse_reference() -> PulseReference:
    """Load the pulse reference from the repository's shared assets."""
    source = Path(__file__).resolve().parents[1] / 'assets/pulse-reference.json'
    return read_document(PulseReference, source)
