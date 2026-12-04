"""Models for version 1 of the network case file."""

from itertools import pairwise
from math import isfinite
from typing import Annotated, Literal

from pydantic import AfterValidator, BeforeValidator, Field, model_validator
from pydantic.json_schema import SkipJsonSchema  # noqa: TC002

from bohaemia.case._json import StrictDocument


def _nonblank(value: str) -> str:
    if not value.strip():
        msg = 'expected a non-empty string'
        raise ValueError(msg)
    return value


def _present(value: object) -> object:
    if value is None:
        msg = 'omit this field to leave it unspecified'
        raise ValueError(msg)
    return value


def _ordered_knots(knots: list[list[float]]) -> list[list[float]]:
    if any(a[0] >= b[0] or not isfinite(b[0] - a[0]) for a, b in pairwise(knots)):
        msg = 'signal times must be strictly increasing with finite intervals'
        raise ValueError(msg)
    return knots


type Identifier = Annotated[str, Field(min_length=1, pattern=r'\S'), AfterValidator(_nonblank)]
type Knot = Annotated[list[float], Field(min_length=2, max_length=2)]
type Knots = Annotated[list[Knot], Field(min_length=1), AfterValidator(_ordered_knots)]


class PeriodicSignal(StrictDocument):
    period_s: Annotated[float, Field(gt=0)]
    knots: Knots

    @model_validator(mode='after')
    def check_period(self) -> PeriodicSignal:
        """Require knots covering one complete period."""
        if self.knots[0][0] != 0 or self.knots[-1][0] != self.period_s:
            msg = 'periodic signal knots must start at zero and end at period_s'
            raise ValueError(msg)
        return self


type Signal = float | Knots | PeriodicSignal


class _ReferenceWallInput(StrictDocument):
    reference_area_m2: float
    reference_pressure_pa: float
    reference_wave_speed_m_per_s: float


class ExponentialWallInput(_ReferenceWallInput):
    kind: Literal['exponential'] = 'exponential'
    alpha: float
    gamma_pa_s_per_m: float


class SquareRootWallInput(_ReferenceWallInput):
    kind: Literal['square_root']


class ReymondElasticWallInput(StrictDocument):
    kind: Literal['reymond_elastic', 'reymond_viscoelastic']
    reference_area_m2: float
    reference_pressure_pa: float
    reference_distensibility_per_pa: float
    external_pressure_pa: float = 0.0
    creep_coefficient: Annotated[float, Field(ge=0)] = 0.0

    @model_validator(mode='after')
    def check_creep(self) -> ReymondElasticWallInput:
        """Require a positive creep coefficient for the memory-dependent wall."""
        if (self.kind == 'reymond_viscoelastic') != (self.creep_coefficient > 0):
            msg = 'positive creep_coefficient requires kind reymond_viscoelastic'
            raise ValueError(msg)
        return self


type WallInput = ExponentialWallInput | SquareRootWallInput | ReymondElasticWallInput


class PressureInitial(StrictDocument):
    pressure_pa: float
    flow_m3_per_s: float


class CellInitial(StrictDocument):
    area_m2: float
    flow_m3_per_s: float


class FrictionInput(StrictDocument):
    dynamic_viscosity_pa_s: float
    profile_exponent: float


class VesselInput(StrictDocument):
    inlet: Identifier
    outlet: Identifier
    length_m: float
    cells: int
    wall: WallInput
    initial: PressureInitial | list[CellInitial]
    outlet_wall: Annotated[WallInput | SkipJsonSchema[None], BeforeValidator(_present)] = Field(
        default_factory=lambda: None,
    )
    friction: Annotated[FrictionInput | SkipJsonSchema[None], BeforeValidator(_present)] = Field(
        default_factory=lambda: None,
    )


class ActivationInput(StrictDocument):
    period_s: float
    rise_time_s: float
    decay_time_s: float
    rise_exponent: float
    decay_exponent: float


class VentricleInput(StrictDocument):
    activation: ActivationInput
    end_systolic_elastance_pa_per_m3: float
    systolic_volume_intercept_m3: float
    passive_pressure_scale_pa: float
    passive_stiffness_per_m3: float


class IdealValveInput(StrictDocument):
    kind: Literal['ideal']
    resistance_pa_s_per_m3: float


class MynardValveInput(StrictDocument):
    kind: Literal['mynard']
    minimum_area_m2: float
    maximum_area_m2: float
    effective_length_m: float
    opening_rate_per_pa_s: float
    closing_rate_per_pa_s: float


type ValveInput = Annotated[IdealValveInput | MynardValveInput, Field(discriminator='kind')]


class ValveInitial(StrictDocument):
    opening: float
    flow_m3_per_s: float


class VentricularInitial(StrictDocument):
    volume_m3: float
    mitral: ValveInitial
    aortic: ValveInitial


class VentricularInput(StrictDocument):
    kind: Literal['ventricular_inlet']
    ventricle: VentricleInput
    mitral_valve: ValveInput
    aortic_valve: ValveInput
    atrial_pressure_pa: Signal
    initial: VentricularInitial


class ReymondVentricularInput(StrictDocument):
    kind: Literal['reymond_ventricular_inlet']
    elastance_pa_per_m3: PeriodicSignal
    dead_volume_m3: Annotated[float, Field(ge=0)]
    filling_pressure_pa: float
    filling_resistance_pa_s_per_m3: Annotated[float, Field(gt=0)]
    resistance_coefficient_s_per_m3: Annotated[float, Field(ge=0)]
    initial_volume_m3: Annotated[float, Field(gt=0)]

    @model_validator(mode='after')
    def check_elastance(self) -> ReymondVentricularInput:
        """Require positive, continuous periodic isovolumic elastance."""
        knots = self.elastance_pa_per_m3.knots
        if knots[0][1] != knots[-1][1] or any(value <= 0 for _, value in knots):
            msg = 'isovolumic elastance must be positive and match at both ends of the period'
            raise ValueError(msg)
        if self.initial_volume_m3 <= self.dead_volume_m3:
            msg = 'initial ventricular volume must exceed the dead volume'
            raise ValueError(msg)
        return self


class PrescribedInput(StrictDocument):
    kind: Literal['prescribed_flow']
    flow_m3_per_s: Signal


class JunctionInput(StrictDocument):
    kind: Literal['lossless_junction', 'static_pressure_junction']


class ImpedanceInput(StrictDocument):
    kind: Literal['terminal_impedance']
    impedance_pa_s_per_m3: float
    reference_pressure_pa: float
    reference_flow_m3_per_s: float


class WindkesselInput(StrictDocument):
    kind: Literal['windkessel']
    proximal_resistance_pa_s_per_m3: float
    distal_resistance_pa_s_per_m3: float
    compliance_m3_per_pa: float
    distal_pressure_pa: float
    initial_capacitor_pressure_pa: float


type NodeInput = Annotated[
    PrescribedInput
    | VentricularInput
    | ReymondVentricularInput
    | JunctionInput
    | ImpedanceInput
    | WindkesselInput,
    Field(discriminator='kind'),
]


class ProbeInput(StrictDocument):
    vessel: Identifier
    position_m: float


def _integer_order(value: object) -> int:
    if type(value) is not int:
        msg = 'accuracy_order must be an integer'
        raise ValueError(msg)
    return value


class SimulationInput(StrictDocument):
    start_time_s: float
    end_time_s: float
    cfl: float
    accuracy_order: Annotated[Literal[1, 3], BeforeValidator(_integer_order)] = 3


class CaseInput(StrictDocument):
    schema_version: Literal[1]
    density_kg_per_m3: Annotated[float, Field(gt=0)]
    simulation: SimulationInput
    vessels: dict[Identifier, VesselInput]
    nodes: dict[Identifier, NodeInput]
    probes: dict[Identifier, ProbeInput]
