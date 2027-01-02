import pytest

from tools.viscous_windkessel_reference import fixture_tube, harmonic_reference, reference_report


def test_harmonic_windkessel_reference_satisfies_both_boundaries_and_balances_energy() -> None:
    tube = fixture_tube()
    phases = harmonic_reference(tube)
    outlet = phases['outlet']
    assert phases['inlet'].flow == pytest.approx(tube.amplitude, abs=1e-18)
    capacitor = outlet.pressure - tube.proximal * outlet.flow
    assert 1j * tube.omega * tube.compliance * capacitor == pytest.approx(
        outlet.flow - capacitor / tube.distal, abs=1e-18
    )
    report = reference_report(tube)
    assert all(case['meets_refinement_and_power_limits'] for case in report['cases'].values())
    assert report['cases']['elastic']['mean_power']['wall_w'] == 0
    assert report['cases']['viscous']['mean_power']['wall_w'] > 0
