import json
from math import sqrt
from pathlib import Path

import pytest

from bohaemia.boundary_conditions import TerminalImpedance, prescribed_inlet_state
from bohaemia.case import CaseFormatError, load_case
from bohaemia.case.results import record_case
from bohaemia.vessel import ElasticCharacteristics, SquareRootWallLaw, VesselEnd, VesselState

EXAMPLES = Path(__file__).resolve().parents[1] / 'examples'
WALL = SquareRootWallLaw(6e-4, 10_000, 6, 1_060)


@pytest.mark.parametrize('ratio', [0.25, 0.999999, 1, 1.000001, 4])
def test_square_root_pressure_and_characteristic_relations(ratio: float) -> None:
    area = WALL.reference_area * ratio
    c0 = WALL.reference_wave_speed
    scale = WALL.density * c0**2
    pressure = WALL.pressure(area)
    speed = WALL.wave_speed(area)
    integral = WALL.characteristic_integral(area)
    assert pressure == pytest.approx(WALL.reference_pressure + 2 * scale * (sqrt(ratio) - 1))
    assert WALL.area(pressure) == pytest.approx(area, rel=1e-13, abs=0)
    assert speed == pytest.approx(c0 * ratio**0.25, rel=1e-13)
    assert WALL.pressure_derivative(area) * area / WALL.density == pytest.approx(speed**2)
    assert integral == pytest.approx(4 * (speed - c0), abs=1e-13)
    assert WALL.area_from_characteristic_integral(integral) == pytest.approx(area, rel=1e-13, abs=0)
    assert WALL.pressure_flux_primitive(area) == pytest.approx(
        2 / 3 * c0**2 * WALL.reference_area * (ratio**1.5 - 1),
        abs=1e-16,
    )


def test_square_root_rejects_collapsed_and_out_of_domain_states() -> None:
    threshold = WALL.reference_pressure - 2 * WALL.density * WALL.reference_wave_speed**2
    with pytest.raises(ValueError, match='area range'):
        WALL.area(threshold)
    with pytest.raises(ValueError, match='area range'):
        WALL.area_from_characteristic_integral(-4 * WALL.reference_wave_speed)
    with pytest.raises(ValueError, match='area must be finite and positive'):
        WALL.pressure(0)


def test_square_root_boundaries_preserve_the_outgoing_characteristics() -> None:
    interior = VesselState(WALL.reference_area, 0)
    area = interior.area * 1.1
    speed_difference = WALL.characteristic_integral(area)
    expected_flow = area * speed_difference
    impedance = TerminalImpedance.matched(WALL).impedance
    outlet = TerminalImpedance(impedance, WALL.pressure(area) + impedance * expected_flow)
    characteristic = ElasticCharacteristics(WALL)
    for end, state in (
        (VesselEnd.INLET, prescribed_inlet_state(WALL, interior, flow=expected_flow)),
        (VesselEnd.OUTLET, outlet.state(WALL, interior)),
    ):
        assert state.area == pytest.approx(area, rel=1e-13)
        assert state.flow == pytest.approx(
            expected_flow if end is VesselEnd.INLET else -expected_flow
        )
        assert characteristic.interior_invariant(state, end=end) == pytest.approx(0, abs=1e-13)

    # At the resting inlet, the positive sonic limit solves x = 1 + x/4.
    with pytest.raises(ValueError, match='no solution on the connected subcritical branch'):
        prescribed_inlet_state(WALL, interior, flow=0.02)


@pytest.mark.parametrize('example', ['prescribed-flow.json', 'ventricular-inlet.json'])
def test_square_root_runs_through_network_case_loader(tmp_path: Path, example: str) -> None:
    data = json.loads((EXAMPLES / example).read_text(encoding='utf-8'))
    for vessel in data['vessels'].values():
        for name in vessel.keys() & {'wall', 'outlet_wall'}:
            section = vessel[name]
            section['kind'] = 'square_root'
            del section['alpha'], section['gamma_pa_s_per_m']
    source = tmp_path / 'square-root.json'
    source.write_text(json.dumps(data), encoding='utf-8')
    case = load_case(source)
    result = record_case(case, sample_intervals=12)
    assert result.time_s[-1] == case.end_time
    assert result.conservation.arteries.inflow_m3 > 0
    assert result.conservation.arteries.residual_m3 == pytest.approx(0, abs=1e-15)
    if example == 'prescribed-flow.json':
        original = json.loads((EXAMPLES / example).read_text(encoding='utf-8'))
        data['vessels']['proximal']['outlet_wall'] = original['vessels']['proximal']['outlet_wall']
        source.write_text(json.dumps(data), encoding='utf-8')
        with pytest.raises(CaseFormatError, match='must use the same constitutive law'):
            load_case(source)
