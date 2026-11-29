"""Integrated two/three-CV native IO and independent-history qualification."""

from dataclasses import asdict
import csv
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from nyl12_covalent import relay_final_bootstrap as boot
from nyl12_covalent import relay_umbrella_diagnostics as diag
from nyl12_covalent.relay_pooled_estimator import KT, fit_logweights
from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_analysis_io import digest, load_block
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies

BASE = Path(
    "qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
)
SIDECAR = BASE / "analysis/pmf_feature_diagnosis_20261129/sampling/sidecar"
_spec = importlib.util.spec_from_file_location(
    "joint_collection", SIDECAR / "collection.py"
)
assert _spec is not None and _spec.loader is not None
collection = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(collection)
NAMES = ("q_acyl", "q_act", "q_del")


def window(count: int = 3) -> RelayBiasWindow:
    """Return a declared two/three-CV fixture bias."""
    return RelayBiasWindow(NAMES[:count], (0.0,) * count, (1.0,) * count)


def accepted(tmp_path: Path, name: str, bias: RelayBiasWindow, stage: int) -> Path:
    """Round-trip actual diagnostics CSV format with independent synthetic CVs."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    n = 100
    q = np.random.default_rng(200 + stage).normal(0, 0.2, (n, 3))
    features = [
        dict(zip(NAMES, row, strict=True), q_h=row[1] + row[2], step=i + 1)
        for i, row in enumerate(q)
    ]
    emitted = {
        i + 1: tuple(row[: len(bias.feature_names)]) for i, row in enumerate(q[:-1])
    }
    native, cvs, bounds, mask, _ = diag._native_bias_records(features, emitted, bias, 0)
    computed = cross_bias_energies(dict(zip(NAMES, q.T, strict=True)), [bias])[0]
    observables = tmp_path / "observables.csv"
    with observables.open("w") as stream:
        writer = csv.DictWriter(stream, ["frame", "time_ps", "q_acyl", "q_h"])
        writer.writeheader()
        for i, row in enumerate(q):
            writer.writerow(
                dict(
                    frame=i + 1,
                    time_ps=stage * 5 + (i + 1) * 0.05,
                    q_acyl=row[0],
                    q_h=row[1] + row[2],
                )
            )
    output = tmp_path / "raw_features.csv"
    diag._write_features_csv(
        output, observables, features, native, cvs, bounds, mask, computed
    )
    process = tmp_path / "process.json"
    process.write_text('{"exit_status":0}')
    source = tmp_path / "independent_native_fixture.json"
    source.write_text(json.dumps(dict(stage=stage, window=name, emitted=emitted)))
    proof = dict(
        accepted=True,
        exit_status=0,
        frames_censored=0,
        coordinates_finite=True,
        energies_finite=True,
        temperature_K=300,
        physical_hamiltonian_sha256="a" * 64,
        csv_file=output.name,
        csv_sha256=digest(output),
        process_file=process.name,
        process_sha256=digest(process),
        source_sha256={source.name: digest(source)},
        window=name,
        frames=n,
        sampled_duration_ps=5,
        native_bias_source="amber_dumpave_independent_CVs",
        native_cv_quantization_A=0.0005,
        coordinate_serialization_tolerance_A=0,
        native_bias_evaluated_frames=99,
        native_bias_unevaluated_terminal_frames=1,
    )
    receipt = tmp_path / "analysis_acceptance.json"
    receipt.write_text(json.dumps(proof))
    return receipt


def reference() -> dict:
    """Return explicit common physical method contract."""
    return dict(
        temperature_K=300, physical_hamiltonian_sha256="a" * 64, diagnostic_columns=[]
    )


def test_window_dimensions_roundtrip_and_legacy_exact() -> None:
    """All dimensions are explicit; JSON and legacy cross energies are exact."""
    bias = window()
    restored = RelayBiasWindow(**json.loads(json.dumps(asdict(bias))))
    assert restored.restraint_text() == bias.restraint_text()
    assert bias.restraint_text().count("&rst") == 3
    q = np.random.default_rng(42).normal(size=(400, 3))
    pair = window(2)
    matrix = cross_bias_energies(dict(zip(NAMES, q.T, strict=True)), [pair, bias])
    np.testing.assert_array_equal(matrix[0], q[:, 0] ** 2 + q[:, 1] ** 2)
    np.testing.assert_array_equal(matrix[1], matrix[0] + q[:, 2] ** 2)
    for kwargs in [
        dict(centers_A=(0, 0)),
        dict(force_constants=(1, 1)),
        dict(feature_names=("q_act", "q_act", "q_del")),
        dict(feature_names=("q_act",)),
        dict(feature_names=("q_act", "q_del", "missing")),
    ]:
        with pytest.raises(ValueError):
            RelayBiasWindow(**(asdict(bias) | kwargs))


@pytest.mark.parametrize("count", [2, 3])
def test_native_csv_receipt_roundtrip(tmp_path: Path, count: int) -> None:
    """Native diagnostic writer, immutable loader and parity accept both widths."""
    bias = window(count)
    receipt = accepted(tmp_path, "w", bias, 0)
    data = load_block(
        receipt, temperature=300, hamiltonian="a" * 64, diagnostic_columns=[]
    )
    assert data["native_cv_values_A"].shape == (100, count)
    assert validate_parity(data, bias)["evaluated_frames"] == 99
    with pytest.raises(ValueError, match="CVparity"):
        validate_parity(dict(data, native_cv_values_A=np.zeros((100, 4))), bias)
    csv_path = tmp_path / "raw_features.csv"
    csv_path.write_text(csv_path.read_text().replace("native_cv_2_A", "native_cv_4_A"))
    proof = json.loads(receipt.read_text())
    proof["csv_sha256"] = digest(csv_path)
    receipt.write_text(json.dumps(proof))
    with pytest.raises(ValueError, match="columns"):
        load_block(
            receipt, temperature=300, hamiltonian="a" * 64, diagnostic_columns=[]
        )


def test_declared_three_cv_dumpave(tmp_path: Path) -> None:
    """DUMPAVE width is declared; unexpected/missing fields fail explicitly."""
    path = tmp_path / "dumpave.dat"
    path.write_text("0 0 1 2\n0 0 1 2\n100 0.1 1.1 2.1\n")
    assert diag._read_dumpave(path, 3)[100] == (0.1, 1.1, 2.1)
    with pytest.raises(ValueError, match="Expected"):
        diag._read_dumpave(path)
    with pytest.raises(ValueError, match="declared"):
        diag._read_dumpave(path, 4)
    path.write_text("100 nan 1 2\n")
    with pytest.raises(ValueError, match="nonfinite"):
        diag._read_dumpave(path, 3)


def test_actual_mixed_registry_discard_and_bootstrap(tmp_path: Path) -> None:
    """Real loader path retains all independent histories and discards5ps once.

    Samples/native-like DUMPAVE values are synthetic: no production claim.
    Actual MBAR refits and circular draws are exercised without mocking.
    """
    ref = reference()
    cohorts = []
    for count in [2, 3]:
        rows = []
        base = tmp_path / f"cv{count}"
        for owner in ["original", "late"]:
            label = f"w_{owner}"
            bias = window(count)
            stages = []
            for stage in range(3):
                name = f"{stage + 8:02d}_production"
                accepted(base / label / name, label, bias, stage)
                stages.append(
                    dict(
                        label=name,
                        kind="production",
                        steps=10000,
                        bias=asdict(bias),
                        pmf_included=True,
                    )
                )
            rows.append(
                dict(
                    label=label,
                    bias=asdict(bias),
                    stages=stages,
                    source_lineage=dict(owner=owner),
                )
            )
        prepared = base / "prepared.json"
        prepared.write_text(json.dumps(dict(ref, windows=rows)))
        cohorts.append(
            dict(
                prepared=str(prepared),
                sha256=digest(prepared),
                workers=2,
                labels=[r["label"] for r in rows],
                feature_names=list(bias.feature_names),
            )
        )
    registry = dict(cohorts=cohorts, expected_workers=4)
    workers = collection.plans(registry, ref)
    data = collection.collect(workers, ref, 15)
    assert data["counts"].tolist() == [200] * 4
    assert len(data["proofs"]) == 12 and len(data["states"]) == 4
    assert len({s["state_id"] for s in data["states"]}) == 4
    assert all(s["discard_once_ps"] == 5 for s in data["states"])
    for i, (_, row, base) in enumerate(workers):
        retained = load_block(
            base / row["label"] / "09_production/analysis_acceptance.json",
            temperature=300,
            hamiltonian="a" * 64,
            diagnostic_columns=[],
        )["values"]
        np.testing.assert_array_equal(data["q"][i * 200 : i * 200 + 100], retained)
    reduced = (
        cross_bias_energies(
            dict(zip(NAMES, data["q"].T, strict=True)),
            [RelayBiasWindow(**s["bias"]) for s in data["states"]],
        )
        / KT
    )
    lw, fit = fit_logweights(reduced, data["counts"])
    assert reduced.shape == (4, 800) and fit["connected"]
    assert np.exp(lw).sum() == pytest.approx(1)
    p = dict(
        x=dict(
            values=data["q"][:, 0],
            mask=np.ones(800, bool),
            edges=np.array([-2, 0, 2]),
            reference=0,
        )
    )
    result = boot.circular_bootstrap(reduced, data["counts"], p, 100, workers=1)
    assert result["counts"] == [200] * 4 and result["replicates"] == 200
    assert result["projections"]["x"]["disconnected_replicates"] == 0
    for seed in range(8):
        ids = boot.circular_indices(data["counts"], 100, seed)
        for i in range(4):
            assert np.all((ids[i * 200 : (i + 1) * 200] // 200) == i)
    registry["cohorts"][1].pop("feature_names")
    with pytest.raises(ValueError, match="CV order"):
        collection.plans(registry, ref)
    with pytest.raises(ValueError, match="Duplicate"):
        collection.collect(workers * 2, ref, 15)
