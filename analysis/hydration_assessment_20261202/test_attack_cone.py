"""Basic geometry checks for the private attack-cone diagnostic."""

import numpy as np

from attack_cone import cone_points, screen


def test_cone_radial_and_angular_limits() -> None:
    """Sampled points satisfy the declared ranges around translated axes."""
    carbon = np.array([12.0, -4.0, 6.0])
    oxygen = carbon + np.array([0.3, 1.2, -0.2])
    points = cone_points(carbon, oxygen)
    vectors = points - carbon
    radii = np.linalg.norm(vectors, axis=1)
    axis = (oxygen - carbon) / np.linalg.norm(oxygen - carbon)
    angles = np.degrees(np.arccos(vectors @ axis / radii))
    assert points.shape == (4032, 3)
    np.testing.assert_allclose([radii.min(), radii.max()], [2.8, 3.5])
    np.testing.assert_allclose([angles.min(), angles.max()], [95, 125])
    np.testing.assert_allclose(cone_points(carbon + 5, oxygen + 5), points + 5)


def test_screen_detects_complete_shell_blockage() -> None:
    """A synthetic oversized sphere blocks every point with known shortfall."""
    data = {
        "site": {
            "13905": [-1, 0, 0],
            "13916": [0, 1, 0],
            "19916": [0, 0, 0],
            "19917": [0, 0, 1],
        },
        "water_oxygen_rmin_A": 1.0,
        "atoms_within8A": [
            {"parent_atom": 1, "category": "protein", "rmin_A": 9.0, "xyz_A": [0, 0, 0]}
        ],
    }
    result = screen(data)["screen"]["solute_heavy_scale0.8"]
    assert result["clear_sites"] == 0
    assert result["top_dominant_blockers"][0]["blocked_sites"] == 4032
    np.testing.assert_allclose(result["least_blocked_maximum_shortfall_A"], 4.5)
