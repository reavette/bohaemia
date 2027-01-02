from itertools import pairwise

import pytest

from bohaemia.case import load_case
from tools._wall_windkessel import manufactured_case
from tools.wall_viscosity_benchmark import EXAMPLE

FLOW_RATE = 'flow_transport_m3_per_s2'


def test_smooth_zero_gradient_outlet_converges_and_recovers_exact_trace() -> None:
    base = load_case(EXAMPLE)
    grids = [manufactured_case(base, cells, 0.0) for cells in (64, 128, 256)]
    for result in grids:
        errors = result['signed_outlet_errors']
        rates = result['cell_rate_errors']
        assert result['exact_outlet']['viscous_pressure_pa'] == 0
        assert errors['exact_trace_elastic_pressure_pa'] == pytest.approx(0, abs=1e-8)
        assert rates['flow_viscous_m3_per_s2']['outlet_region_max_abs'] == pytest.approx(
            0, abs=1e-12
        )
    for coarse, fine in pairwise(grids):
        p0 = coarse['signed_outlet_errors']['resolved_elastic_pressure_pa']
        p1 = fine['signed_outlet_errors']['resolved_elastic_pressure_pa']
        assert p0 / p1 == pytest.approx(8, rel=0.02)
        q0 = coarse['cell_rate_errors'][FLOW_RATE]['signed_last_cell']
        q1 = fine['cell_rate_errors'][FLOW_RATE]['signed_last_cell']
        assert q0 / q1 == pytest.approx(4, rel=0.02)


def test_nonzero_viscous_pressure_error_remains_with_an_exact_outgoing_trace() -> None:
    base = load_case(EXAMPLE)
    grids = [manufactured_case(base, cells, 1.0) for cells in (64, 128, 256)]
    for result in grids:
        errors = result['signed_outlet_errors']
        assert errors['viscous_pressure_pa'] == -result['exact_outlet']['viscous_pressure_pa']
        assert errors['exact_trace_elastic_pressure_pa'] == pytest.approx(-0.5564, abs=1e-4)
        assert errors['exact_trace_with_viscous_offset_pressure_pa'] == pytest.approx(0, abs=1e-8)
        assert errors['exact_trace_with_viscous_offset_flow_m3_per_s'] == pytest.approx(
            0, abs=1e-14
        )
        expected = sum(
            result[key][FLOW_RATE]
            for key in (
                'last_cell_outlet_flux_reconstruction',
                'last_cell_outlet_flux_closure',
                'last_cell_transport_with_exact_outlet_flux',
            )
        )
        assert result['cell_rate_errors'][FLOW_RATE]['signed_last_cell'] == pytest.approx(expected)
    for coarse, fine in pairwise(grids):
        assert fine['last_cell_outlet_flux_closure'][FLOW_RATE] == pytest.approx(
            2 * coarse['last_cell_outlet_flux_closure'][FLOW_RATE]
        )
