"""Record synchronised probes, boundary states and volume balances."""

from bisect import bisect_right
from dataclasses import dataclass, field
from itertools import pairwise
from math import fsum, isfinite, pi, sqrt
from typing import TYPE_CHECKING, Literal, TypedDict

from pydantic import Field, model_validator

from bohaemia.boundary_conditions import NetworkJunction, VentricularInlet, WindkesselOutlet
from bohaemia.case._json import StrictDocument
from bohaemia.discretisation import ElasticFiniteVolume
from bohaemia.discretisation._quadratic import THIRD_ORDER
from bohaemia.heart.valves import VALVE_EVENT_OPENING_FRACTION, MynardValve
from bohaemia.vessel import VesselEnd

if TYPE_CHECKING:
    from collections.abc import Callable, Mapping

    from bohaemia.boundary_conditions import JunctionEndpoint
    from bohaemia.case import NetworkCase, Probe
    from bohaemia.network import (
        ElasticNetworkSolver,
        NetworkSnapshot,
        NetworkStep,
        NetworkVessel,
        ValveTransition,
    )
    from bohaemia.vessel import WallLaw


class ProbeSample(StrictDocument):
    """Local vessel pressure and kinematics in SI units."""

    area_m2: float
    flow_m3_per_s: float
    diameter_m: float
    velocity_m_per_s: float
    pressure_pa: float


class ProbeTrace(StrictDocument):
    """Fixed position and samples on the common clock."""

    vessel: str
    position_m: float
    samples: list[ProbeSample]


class VentricularSample(StrictDocument):
    """Chamber, valve and resolved aortic-root measurements in SI units."""

    pressure_pa: float
    volume_m3: float
    mitral_flow_m3_per_s: float
    aortic_flow_m3_per_s: float
    mitral_opening: float
    aortic_opening: float
    aortic_root_pressure_pa: float | None
    aortic_root_velocity_m_per_s: float | None


class ValveEvents(StrictDocument):
    """Times at which a valve crosses the half-open position."""

    opening_s: list[float]
    closing_s: list[float]


class VentricularTrace(StrictDocument):
    """One ventricular inlet with samples and independently timed events."""

    vessel: str
    samples: list[VentricularSample]
    mitral_events: ValveEvents
    aortic_events: ValveEvents


class OutletSample(StrictDocument):
    """Windkessel pressure and flows on either side of the compliance."""

    capacitor_pressure_pa: float
    inflow_m3_per_s: float | None
    distal_flow_m3_per_s: float


class VolumeBalance(StrictDocument):
    """Storage change and signed time-integrated inflow and outflow."""

    storage_change_m3: float
    inflow_m3: float
    outflow_m3: float
    residual_m3: float


class Conservation(StrictDocument):
    """Volume balances using the accepted boundary flows."""

    arteries: VolumeBalance
    vessels: dict[str, VolumeBalance]
    ventricles: dict[str, VolumeBalance]
    junction_residual_m3: dict[str, float]
    windkessels: dict[str, VolumeBalance] = Field(default_factory=dict)
    network: VolumeBalance | None = None


class CaseResult(StrictDocument):
    """Versioned network measurements on one physical clock."""

    schema_version: Literal[1]
    time_s: list[float]
    accepted_steps: int
    probes: dict[str, ProbeTrace]
    ventricles: dict[str, VentricularTrace]
    windkessels: dict[str, list[OutletSample]]
    conservation: Conservation

    @model_validator(mode='after')
    def check_clock(self) -> CaseResult:
        """Require a common ordered clock and one row per time in each trace."""
        if not self.time_s or any(a >= b for a, b in pairwise(self.time_s)):
            msg = 'result times must be strictly increasing and non-empty'
            raise ValueError(msg)
        traces = (
            *(probe.samples for probe in self.probes.values()),
            *(ventricle.samples for ventricle in self.ventricles.values()),
            *self.windkessels.values(),
        )
        if any(len(trace) != len(self.time_s) for trace in traces):
            msg = 'each trace must contain one sample per time on the result clock'
            raise ValueError(msg)
        return self


class _ValveEvents(TypedDict):
    opening_s: list[float]
    closing_s: list[float]


def _empty_events() -> _ValveEvents:
    return {'opening_s': [], 'closing_s': []}


def _record_crossing(
    events: _ValveEvents, times: tuple[float, float], old: float, new: float
) -> None:
    threshold = VALVE_EVENT_OPENING_FRACTION
    if (old > threshold) != (new > threshold):
        key = 'opening_s' if new > threshold else 'closing_s'
        start, end = times
        crossing = start + (end - start) * ((threshold - old) / (new - old))
        events[key].append(crossing)


def _record_transition(events: _ValveEvents, transition: ValveTransition | None) -> None:
    if transition is not None:
        key = 'opening_s' if transition.opens else 'closing_s'
        events[key].append(transition.time)


@dataclass(frozen=True, slots=True)
class _CellProbe:
    probe: Probe
    index: int
    wall: WallLaw
    end: VesselEnd | None
    offset: float | None

    @classmethod
    def at(cls, probe: Probe, vessel: NetworkVessel, *, quadratic: bool) -> _CellProbe:
        operator = vessel.operator
        grid = operator.grid
        width = grid.cell_width
        index = bisect_right(range(grid.cell_count), probe.position_m, key=lambda i: i * width) - 1
        wall = (
            operator.wall
            if isinstance(operator, ElasticFiniteVolume)
            else operator.cell_walls[index]
        )
        end = None
        if probe.position_m == 0:
            end = VesselEnd.INLET
        elif probe.position_m == grid.length:
            end = VesselEnd.OUTLET
        offset = None
        if quadratic:
            offset = probe.position_m / width - index - 0.5
            if not isinstance(operator, ElasticFiniteVolume):
                wall = operator.wall_at(probe.position_m)
        return cls(probe, index, wall, end, offset)


def _lerp(old: float, new: float, weight: float) -> float:
    return (1 - weight) * old + weight * new


def _probe_sample(area: float, flow: float, pressure: float) -> dict[str, float]:
    return {
        'area_m2': area,
        'flow_m3_per_s': flow,
        'diameter_m': 2 * sqrt(area / pi),
        'velocity_m_per_s': flow / area,
        'pressure_pa': pressure,
    }


@dataclass(frozen=True, slots=True)
class _SampleTime:
    time: float
    before: NetworkSnapshot
    after: NetworkSnapshot
    step: NetworkStep | None
    resolved_ends: Mapping[tuple[str, VesselEnd], JunctionEndpoint] | None = None

    @property
    def weight(self) -> float:
        if self.step is None:
            return 0.0
        return (self.time - self.before.time) / (self.after.time - self.before.time)

    def boundary(self, vessel: str, end: VesselEnd) -> JunctionEndpoint | None:
        if self.resolved_ends is not None:
            return self.resolved_ends.get((vessel, end))
        if self.step is not None:
            return self.step.boundary_states.get((vessel, end))
        return None

    def probe(self, location: _CellProbe, solver: ElasticNetworkSolver) -> dict[str, float]:
        if location.end is not None:
            boundary = self.boundary(location.probe.vessel, location.end)
            if boundary is not None:
                state = boundary.state
                return _probe_sample(
                    state.area, state.flow, boundary.operator.wall.pressure(state.area)
                )
        before = self.before.states[location.probe.vessel]
        if location.offset is not None:
            state, wall = solver.reconstructed_probe_state(
                location.probe.vessel,
                self.before,
                (location.index, location.offset),
                location.wall,
            )
            pressure = wall.pressure(state.area) + solver.viscous_pressure(
                location.probe.vessel, before, location.probe.position_m
            )
            return _probe_sample(state.area, state.flow, pressure)
        old = before[location.index]
        new = self.after.states[location.probe.vessel][location.index]
        area = _lerp(old.area, new.area, self.weight)
        flow = _lerp(old.flow, new.flow, self.weight)
        pressure = location.wall.pressure(area)
        if self.step is not None and location.wall.gamma:
            area_rate = (new.area - old.area) / (self.after.time - self.before.time)
            pressure += location.wall.viscous_pressure(area, area_rate=area_rate)
        return _probe_sample(area, flow, pressure)

    def ventricular(
        self, name: str, trace: _HeartTrace, *, instantaneous: bool
    ) -> dict[str, float | None]:
        old, new = self.before.ventricular_states[name], self.after.ventricular_states[name]
        volume = _lerp(old.volume, new.volume, self.weight)
        root = self.boundary(trace.vessel, VesselEnd.INLET)
        isovolumic_pressure = trace.inlet.ventricle.pressure(self.time, volume)
        mitral_flow, aortic_flow = new.mitral.flow, new.aortic.flow
        mitral_opening = _lerp(old.mitral.opening, new.mitral.opening, self.weight)
        aortic_opening = _lerp(old.aortic.opening, new.aortic.opening, self.weight)
        if instantaneous:
            mitral = trace.inlet.resolve_mitral(old, self.time, isovolumic_pressure).state
            mitral_flow, mitral_opening = mitral.flow, mitral.opening
            aortic_flow = root.state.flow if root is not None else old.aortic.flow
            aortic_opening = (
                old.aortic.opening
                if isinstance(trace.inlet.aortic_valve, MynardValve)
                else float(aortic_flow > 0)
            )
        return {
            'pressure_pa': trace.inlet.reported_pressure(self.time, volume, aortic_flow),
            'volume_m3': volume,
            'mitral_flow_m3_per_s': mitral_flow,
            'aortic_flow_m3_per_s': aortic_flow,
            'mitral_opening': mitral_opening,
            'aortic_opening': aortic_opening,
            'aortic_root_pressure_pa': root.operator.wall.pressure(root.state.area)
            if root
            else None,
            'aortic_root_velocity_m_per_s': root.state.velocity if root else None,
        }

    def outlet(
        self, name: str, vessel: str, solver: ElasticNetworkSolver, *, instantaneous: bool
    ) -> dict[str, float | None]:
        reference_pressure = self.before.capacitor_pressures[name]
        load, pressure = solver.windkessel_state(name, reference_pressure, self.time)
        if instantaneous:
            boundary = self.boundary(vessel, VesselEnd.OUTLET)
            flux = boundary.state.flow if boundary is not None else None
        else:
            flux = self.step.boundary_fluxes[vessel].outlet.area if self.step is not None else None
            elapsed = self.time - self.before.time
            if flux is not None and elapsed > 0:
                pressure = load.advance_pressure(
                    capacitor_pressure=pressure, flow=flux, timestep=elapsed
                )
        return {
            'capacitor_pressure_pa': pressure,
            'inflow_m3_per_s': flux,
            'distal_flow_m3_per_s': load.distal_flow(pressure),
        }


@dataclass(slots=True)
class _Throughput:
    inflow: float = 0.0
    outflow: float = 0.0

    def balance(self, change: float) -> dict[str, float]:
        return {
            'storage_change_m3': change,
            'inflow_m3': self.inflow,
            'outflow_m3': self.outflow,
            'residual_m3': fsum((change, -self.inflow, self.outflow)),
        }


@dataclass(slots=True)
class _HeartTrace:
    inlet: VentricularInlet
    vessel: str
    throughput: _Throughput = field(default_factory=_Throughput)
    mitral_events: _ValveEvents = field(default_factory=_empty_events)
    aortic_events: _ValveEvents = field(default_factory=_empty_events)
    samples: list[dict[str, float | None]] = field(default_factory=list)


class _Recorder:
    def __init__(self, case: NetworkCase, times: list[float]) -> None:
        self.case = case
        self.times = times
        self.index = 0
        self.steps = 0
        self.last: NetworkStep | None = None
        self.quadratic = case.solver.accuracy_order == THIRD_ORDER
        vessels, nodes = case.solver.vessels, case.solver.nodes
        self.probes = {
            name: _CellProbe.at(probe, vessels[probe.vessel], quadratic=self.quadratic)
            for name, probe in case.probes.items()
        }
        self.probe_samples: dict[str, list[dict[str, float]]] = {name: [] for name in self.probes}
        self.ventricles = {
            vessel.inlet: _HeartTrace(node, name)
            for name, vessel in vessels.items()
            if isinstance(node := nodes[vessel.inlet], VentricularInlet)
        }
        self.outlets = {
            vessel.outlet: (name, node)
            for name, vessel in vessels.items()
            if isinstance(node := nodes[vessel.outlet], WindkesselOutlet)
        }
        self.outlet_samples: dict[str, list[dict[str, float | None]]] = {
            name: [] for name in self.outlets
        }
        self.distal_volumes = dict.fromkeys(self.outlets, 0.0)
        self.vessel_flows = {name: _Throughput() for name in vessels}

    def accept(self, step: NetworkStep) -> None:
        self.last = step
        self.steps += 1
        start, end = step.before.time, step.after.time
        dt = end - start
        for name, fluxes in step.boundary_fluxes.items():
            flows = self.vessel_flows[name]
            flows.inflow += fluxes.inlet.area * dt
            flows.outflow += fluxes.outlet.area * dt
        for name, flow in step.windkessel_distal_flows.items():
            self.distal_volumes[name] += flow * dt
        for name, trace in self.ventricles.items():
            old, new = step.before.ventricular_states[name], step.after.ventricular_states[name]
            mitral, aortic = step.ventricular_fluxes.get(name, (new.mitral.flow, new.aortic.flow))
            trace.throughput.inflow += mitral * dt
            trace.throughput.outflow += aortic * dt
            if self.quadratic:
                events = step.valve_events[name]
                _record_transition(trace.mitral_events, events.mitral)
                _record_transition(trace.aortic_events, events.aortic)
            else:
                _record_crossing(
                    trace.mitral_events, (start, end), old.mitral.opening, new.mitral.opening
                )
                _record_crossing(
                    trace.aortic_events, (start, end), old.aortic.opening, new.aortic.opening
                )

        while self.index < len(self.times) and self.times[self.index] < end:
            self._sample(_SampleTime(self.times[self.index], step.before, step.after, step))

    def _sample(self, sample: _SampleTime) -> None:
        for name, probe in self.probes.items():
            self.probe_samples[name].append(sample.probe(probe, self.case.solver))
        for name, trace in self.ventricles.items():
            trace.samples.append(sample.ventricular(name, trace, instantaneous=self.quadratic))
        for name, (vessel, _) in self.outlets.items():
            self.outlet_samples[name].append(
                sample.outlet(name, vessel, self.case.solver, instantaneous=self.quadratic)
            )
        self.index += 1

    def conservation(self, final: NetworkSnapshot) -> dict[str, object]:
        initial = self.case.initial
        vessels, nodes = self.case.solver.vessels, self.case.solver.nodes
        junctions = {
            name: _Throughput() for name, node in nodes.items() if isinstance(node, NetworkJunction)
        }
        vessel_balances = {}
        external = _Throughput()
        network = _Throughput()
        for name, vessel in vessels.items():
            changes = (
                new.area - old.area
                for old, new in zip(
                    initial.states[name],
                    final.states[name],
                    strict=True,
                )
            )
            flows = self.vessel_flows[name]
            vessel_balances[name] = flows.balance(vessel.operator.grid.cell_width * fsum(changes))
            if vessel.inlet in junctions:
                junctions[vessel.inlet].outflow += flows.inflow
            else:
                external.inflow += flows.inflow
                if vessel.inlet not in self.ventricles:
                    network.inflow += flows.inflow
            if vessel.outlet in junctions:
                junctions[vessel.outlet].inflow += flows.outflow
            else:
                external.outflow += flows.outflow
                if vessel.outlet not in self.outlets:
                    network.outflow += flows.outflow
        ventricular_balance = {
            name: trace.throughput.balance(
                final.ventricular_states[name].volume - initial.ventricular_states[name].volume,
            )
            for name, trace in self.ventricles.items()
        }
        windkessel_balance = {
            name: _Throughput(self.vessel_flows[vessel].outflow, self.distal_volumes[name]).balance(
                load.compliance
                * (final.capacitor_pressures[name] - initial.capacitor_pressures[name])
            )
            for name, (vessel, load) in self.outlets.items()
        }
        arterial_balance = external.balance(
            fsum(v['storage_change_m3'] for v in vessel_balances.values())
        )
        network.inflow += fsum(v['inflow_m3'] for v in ventricular_balance.values())
        network.outflow += fsum(self.distal_volumes.values())
        network_storage = fsum(
            (
                arterial_balance['storage_change_m3'],
                *(v['storage_change_m3'] for v in ventricular_balance.values()),
                *(v['storage_change_m3'] for v in windkessel_balance.values()),
            )
        )
        return {
            'vessels': vessel_balances,
            'ventricles': ventricular_balance,
            'arteries': arterial_balance,
            'windkessels': windkessel_balance,
            'network': network.balance(network_storage),
            'junction_residual_m3': {
                name: flow.inflow - flow.outflow for name, flow in junctions.items()
            },
        }

    def finish(self, final: NetworkSnapshot) -> CaseResult:
        if self.quadratic and self.last is not None:
            boundaries = self.case.solver.instantaneous_boundary_states(final)
            self._sample(_SampleTime(final.time, final, final, None, boundaries))
        else:
            before = self.last.before if self.last is not None else final
            self._sample(_SampleTime(final.time, before, final, self.last))
        return CaseResult.model_validate(
            {
                'schema_version': 1,
                'time_s': self.times,
                'accepted_steps': self.steps,
                'probes': {
                    name: {
                        'vessel': loc.probe.vessel,
                        'position_m': loc.probe.position_m,
                        'samples': self.probe_samples[name],
                    }
                    for name, loc in self.probes.items()
                },
                'ventricles': {
                    name: {
                        'vessel': trace.vessel,
                        'samples': trace.samples,
                        'mitral_events': trace.mitral_events,
                        'aortic_events': trace.aortic_events,
                    }
                    for name, trace in self.ventricles.items()
                },
                'windkessels': self.outlet_samples,
                'conservation': self.conservation(final),
            }
        )


def record_case(case: NetworkCase, *, sample_intervals: int = 160) -> CaseResult:
    """Run the case and sample it on an evenly spaced grid including both endpoints."""
    result, _ = record_case_with_state(case, sample_intervals=sample_intervals)
    return result


def record_case_with_state(
    case: NetworkCase,
    *,
    sample_intervals: int = 160,
    on_phase: Callable[[NetworkSnapshot], None] | None = None,
) -> tuple[CaseResult, NetworkSnapshot]:
    """Return the recorded result and the last snapshot for a restart or another beat."""
    if (
        isinstance(sample_intervals, bool)
        or not isinstance(sample_intervals, int)
        or sample_intervals < 1
    ):
        msg = 'sample_intervals must be a positive integer'
        raise ValueError(msg)
    start, end = case.initial.time, case.end_time
    span = end - start
    if not isfinite(span):
        msg = 'the elapsed simulation time must be finite'
        raise ValueError(msg)
    times = [start + span * (i / sample_intervals) for i in range(sample_intervals)] if span else []
    times.append(end)
    if any(a >= b for a, b in pairwise(times)):
        msg = 'sample intervals must produce distinct increasing times'
        raise ValueError(msg)
    recorder = _Recorder(case, times)
    stops = times[1:-1] if recorder.quadratic else ()
    if on_phase is not None and not recorder.quadratic:
        msg = 'accepted phase sampling requires third-order integration'
        raise ValueError(msg)
    phase_times = set(times) if on_phase is not None else set()
    final = case.initial
    for final in case.solve(on_step=recorder.accept, time_stops=stops):
        if on_phase is not None and final.time in phase_times:
            on_phase(final)
    return recorder.finish(final), final
