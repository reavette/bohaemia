# ruff: noqa: INP001
"""Input and restart models for the coupled cardiac benchmark."""

from typing import Annotated, Literal

from pydantic import Field

from bohaemia.case._json import StrictDocument


class Activation(StrictDocument):
    """Double-Hill activation parameters in beat fractions."""

    rise_fraction: float
    decay_fraction: float
    rise_exponent: float
    decay_exponent: float


class Chamber(StrictDocument):
    """Passive ventricular parameters in the published units."""

    passive_pressure_scale_mmhg: float
    passive_stiffness_per_ml: float


class Valves(StrictDocument):
    """Dynamic valve geometry and rate coefficients."""

    minimum_area_m2: float
    mitral_maximum_area_m2: float
    aortic_maximum_area_m2: float
    effective_length_m: float
    opening_rate_per_pa_s: float
    closing_rate_per_pa_s: float


class Arteries(StrictDocument):
    """Parameters for the equivalent arterial tube and distal load."""

    systemic_resistance_mmhg_s_per_ml: float
    characteristic_impedance_mmhg_s_per_ml: float
    arterial_compliance_ml_per_mmhg: float
    outlet_compliance_ml_per_mmhg: float
    distal_pressure_pa: float
    reference_pressure_pa: int | float
    reference_wave_speed_m_per_s: float
    density_kg_per_m3: float
    wall_alpha: float
    wall_gamma_pa_s_per_m: float
    cells: int


class Protocol(StrictDocument):
    """CFL refinement, settling and phase sampling controls."""

    cfl: Annotated[list[float], Field(min_length=1)]
    initial_beats: int
    refinement_beats: int
    sample_intervals: Annotated[int, Field(ge=19)]
    ejection_threshold_ml_per_s: float


class PublishedMeasures(StrictDocument):
    """Published ventricular and aortic comparison targets."""

    end_diastolic_volume_ml: float
    end_diastolic_pressure_mmhg: float
    stroke_volume_ml: float
    ejection_duration_estimated_from_figure_3c_ms: float
    peak_lv_pressure_mmhg: float
    peak_lv_pressure_after_ejection_ms: float
    peak_aortic_flow_ml_per_s: float
    peak_aortic_flow_after_ejection_ms: float
    peak_forward_pressure_after_ejection_ms: float


class CardiacCase(StrictDocument):
    """Contractility, filling pressure and comparison targets for one case."""

    atrial_pressure_pa: float
    end_systolic_elastance_mmhg_per_ml: float
    systolic_volume_intercept_ml: float
    published: PublishedMeasures


class CardiacInputs(StrictDocument):
    """Scientific inputs for the cardiac waveform benchmark."""

    schema_version: Literal[1]
    source: str
    heart_rate_bpm: float
    activation: Activation
    ventricle: Chamber
    valves: Valves
    arteries: Arteries
    protocol: Protocol
    periodicity_limits: dict[str, float]
    refinement_limits: dict[str, float]
    cases: dict[str, CardiacCase]


class CellCheckpoint(StrictDocument):
    """Conserved vessel state in the saved restart."""

    area: float
    flow: float


class ValveCheckpoint(StrictDocument):
    """Opening and flow for a valve in the saved restart."""

    opening: float
    flow: float


class VentricleCheckpoint(StrictDocument):
    """Chamber volume and valve states in the saved restart."""

    volume: float
    mitral: ValveCheckpoint
    aortic: ValveCheckpoint


class Checkpoint(StrictDocument):
    """Complete phase-zero network state in the benchmark fixture."""

    time_s: float
    aorta: list[CellCheckpoint]
    ventricle: VentricleCheckpoint
    capacitor_pressure_pa: float


class Refinement(StrictDocument):
    """Scalar measurements and errors from one CFL setting."""

    cfl: float
    maximum_timestep_s: float
    metrics: dict[str, float]
    periodic_residuals: dict[str, float]
    errors_against_finest: dict[str, float]
    conservation: dict[str, float] | None = None
    wall_time_s: float | None = None


class CardiacReference(StrictDocument):
    """Recorded states, events and traces for one contractility case."""

    cold_start: Checkpoint
    restart: Checkpoint
    events_s: dict[str, list[float]]
    traces_si: dict[str, list[float]]
    refinements: list[Refinement]


class CardiacTraces(StrictDocument):
    """Saved reference results for the cardiac waveform benchmark."""

    schema_version: Literal[1]
    cases: dict[str, CardiacReference]
