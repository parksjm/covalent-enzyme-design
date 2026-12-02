"""Check prospective ramps and actual atom mapping before native preparation."""

import numpy as np
import pytest
from prepare_release import TARGET, ramp_schedule
from nyl12_covalent.relay_umbrella_cv import FEATURES


@pytest.mark.parametrize(
    "start", [[-0.40, -0.16, -2.08], [-0.26, 0.20, -1.19], [-0.33, 0.07, 1.07], TARGET]
)
def test_ramp_never_exceeds_approved_rate(start: list[float]) -> None:
    """Every one ps center increment obeys the prospective velocity bound."""
    centers = np.asarray(ramp_schedule(start))
    np.testing.assert_allclose(centers[0], start)
    np.testing.assert_allclose(centers[-1], TARGET)
    assert np.max(np.abs(np.diff(centers, axis=0))) <= 0.2 + 1e-14


def test_native_carbon_and_proton_mapping() -> None:
    """Exclude the earlier diagnostic carbon typo from production restraints."""
    assert FEATURES["q_acyl"].atom_ids == (19916, 19929, 19916, 13916)
    assert FEATURES["q_act"].atom_ids == (13916, 13917, 13905, 13917)
    assert FEATURES["q_h"].atom_ids == (13916, 13917, 19929, 13917)


def test_quarter_fs_native_clock() -> None:
    """Accept exact quarter-fs output and reject the old half-fs cadence."""
    import diagnostics
    from nyl12_covalent.relay_umbrella_diagnostics import _validate_trajectory_times

    assert diagnostics.native_timing.DT_PS == 0.00025
    times = np.array([0.0025, 0.005], dtype=np.float32)
    assert _validate_trajectory_times(times, 0, 20, 10) == [10, 20]
    with pytest.raises(ValueError, match="integration grid"):
        _validate_trajectory_times(times * 2, 0, 20, 10)
    assert _validate_trajectory_times(np.array([5.0025, 5.005]), 20000, 20, 10) == [
        10,
        20,
    ]


def test_quarter_fs_durations_and_clock_origin() -> None:
    """Map real five-ps blocks and restart times onto quarter-fs steps."""
    from nyl12_covalent.relay_umbrella_diagnostics import _step_origin_from_mdin

    assert 20000 * 0.00025 == 5
    assert 4000 * 0.00025 == 1
    assert 1000 * 0.00025 == 0.25
    assert _step_origin_from_mdin("irest=1,dt=.00025", 5.0) == 20000
    assert _step_origin_from_mdin("irest=0,dt=.00025", 5.0) == 0
