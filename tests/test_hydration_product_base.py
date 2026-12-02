"""Product-amine alternatives retain explicit absence and same-water geometry."""

from __future__ import annotations

import numpy as np

from nyl12_covalent.hydration_pair_product_base import contact, measure


def test_contact_uses_donor_hydrogen_orientation() -> None:
    oxygen = np.array([0.0, 0, 0])
    acceptor = np.array([0.0, 3, 0])
    assert contact(oxygen, np.array([[0, 1, 0], [1, 0, 0]]), acceptor)["accepted"]
    assert not contact(oxygen, np.array([[0, -1, 0], [-1, 0, 0]]), acceptor)["accepted"]


def test_product_amine_can_be_a_base_without_assuming_removal_is_better() -> None:
    parents = (
        13905,
        13906,
        13907,
        13916,
        13917,
        14559,
        14560,
        14578,
        14579,
        19916,
        19917,
        19929,
        19937,
    )
    coords = np.array(
        [
            [10, 10, 10],
            [11, 10, 10],
            [10, 11, 10],
            [-1.3, 0, 0],
            [0, 6.8, 0],
            [20, 20, 20],
            [30, 20, 20],
            [40, 20, 20],
            [50, 20, 20],
            [0, 0, 0],
            [1.2, 0, 0],
            [0, 5.8, 0],
            [0, 5.8, 1],
            [-0.776, 2.898, 0],
            [-0.776, 3.898, 0],
            [0.124, 2.898, 0],
        ],
        dtype=float,
    )
    box = np.array([100, 100, 100, 90, 90, 90])
    waters = np.array([[13, 14, 15]])
    audit = dict(state="retained", site={str(p): i + 1 for i, p in enumerate(parents)})
    result = measure(coords, box, audit, waters)
    candidate = result["joint_attack_base_candidates"][0]
    assert candidate["joint_attack_base"] == ["product_amine"]
    assert candidate["product_amine"]["accepted"]
    assert "product_water_Nalpha_joint" in candidate["one_water_relay"]
    audit["state"] = "removed"
    audit["site"]["19929"] = None
    removed = measure(coords, box, audit, waters)
    assert removed["product_amine_parent_atom"] is None
    assert removed["waters"][0]["product_amine"] is None
    assert removed["waters"][0]["one_water_relay"] is None
    assert not removed["joint_attack_base_candidates"]
    assert not removed["proton_transfer_claimed"]
