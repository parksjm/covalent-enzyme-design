"""Genuine global estimator through all renderers and final acceptance contract."""

import json
from pathlib import Path
import numpy as np
import pytest

import recovery_checkpoint as fits
import recovery_physical as physical
import recovery_plot as rendering


def test_estimator_all_figures_acceptance(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Use real estimator/native summaries/plotting; stub only accepted loader input."""
    source = (
        Path(__file__).parent.parent.parent
        / "three_cv_pipeline_qualification_20261129/controller/run_20261129/baseline/sources.json"
    )
    config = json.loads(source.read_text())["config"]
    path = np.array(config["path_3cv_A"])
    t = np.linspace(0.001, len(path) - 1.001, 200)
    q = np.column_stack(
        [np.interp(t, np.arange(len(path)), path[:, i]) for i in range(3)]
    )
    bias = dict(
        feature_names=["q_acyl", "q_act", "q_del"],
        centers_A=[0, 0, 0],
        force_constants=[0.01, 0.01, 0.01],
        outer_extent_A=10.0,
    )
    frozen = tmp_path / "frozen"
    frozen.mkdir()
    (frozen / "sources.json").write_text(
        json.dumps(
            dict(
                config=config,
                states=[dict(state_id="old", retained_frames=200, bias=bias)],
            )
        )
    )
    np.savez(frozen / "weights.npz", q=q, counts=np.array([200]))
    bound = []
    for owner in ("OG1", "Nalpha"):
        label = "activation_04_" + owner
        bound.append(
            (
                "joint_controls/" + label,
                (
                    {},
                    dict(
                        label=label,
                        bias=bias,
                        source_lineage={},
                        stages=[dict(kind="production"), dict(kind="production")],
                    ),
                    tmp_path,
                ),
            )
        )

    def accepted(workers: list, reference: dict, horizon: int) -> dict:
        label = workers[0][1]["label"]
        return dict(
            q=q[:100],
            counts=np.array([100]),
            states=[dict(state_id=label, bias=bias, retained_frames=100)],
            proofs=[dict(state_id=label, source_sha256={"native": label})],
        )

    def block(base: Path, row: dict, spec: dict, reference: dict) -> dict:
        local = np.tile([-1.5, 0.0, -2.5], (100, 1))
        return dict(
            values=local,
            original_rows=[
                dict(hg1_owner=13916, r_og1_hg1=1.0, r_c_n=1.4, r_c_og1=2.9)
                for _ in local
            ],
        )

    monkeypatch.setattr(fits, "collect", accepted)
    monkeypatch.setattr(physical, "accepted_stage", block)
    output = tmp_path / "result"
    fits.checkpoint(
        bound, {k: 10 for k, _ in bound}, frozen, output, conditional_ci=False
    )
    for name in (
        "pooled_point.png",
        "physical_joint.png",
        "opposite_start_comparison.png",
        "opposite_start_comparison.pdf",
        "relay_full_path.png",
        "relay_full_path.pdf",
        "acceptance.json",
    ):
        assert (output / name).stat().st_size > 0, name
    assert json.loads((output / "acceptance.json").read_text())["process_complete"]
    report = json.loads((output / "point.json").read_text())
    assert report["supplemental_horizon_ps"] == 10 and report["states"] == 3
    assert report["projection_roles"]["BGP"].startswith("diagnostic")
    text = Path(rendering.__file__).read_text()
    assert "frozen45ps" not in text and "independent MBAR states" not in text
    assert not (output / "conditional_ci.json").exists()
