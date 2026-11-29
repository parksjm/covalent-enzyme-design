"""Bounded source-bound mixed-bias qualification; no MD and no production3CV claim."""

from dataclasses import asdict
import hashlib
import importlib.util
import json
import logging
from pathlib import Path
import sys

import numpy as np

from nyl12_covalent.relay_pooled_parity import validate_parity
from nyl12_covalent.relay_umbrella_analysis_io import digest, load_block
from nyl12_covalent.relay_umbrella_cv import RelayBiasWindow, cross_bias_energies

LOGGER = logging.getLogger(__name__)
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
LATEST = BASE / "analysis/latest122_review_20261129_1424"
PREFLIGHT = LATEST / "joint_cv_preflight"
NAMES = ("q_acyl", "q_act", "q_del")


def read(path: Path) -> dict | list:
    """Read one explicit JSON evidence record."""
    return json.loads(path.read_text())


def main() -> None:
    """Qualify all122legacy rows plus one native three-CV row on every frame."""
    sources = read(LATEST / "sources.json")
    data = np.load(LATEST / "dataset.npz")
    q, counts = data["q"], data["counts"]
    states = sources["states"]
    probe = read(PREFLIGHT / "partial_results.json")
    plan = read(PREFLIGHT / "plan.json")
    acceptance = read(PREFLIGHT / "acceptance.json")
    triples = np.array(
        [[row["raw_features_A"][name] for name in NAMES] for row in probe]
    )
    all_q = np.r_[q, triples]
    feature_arrays = dict(zip(NAMES, all_q.T, strict=True))
    old_biases = [RelayBiasWindow(**state["bias"]) for state in states]
    joint = RelayBiasWindow(
        tuple(plan["coordinate_order"]),
        tuple(plan["centers_A"]),
        tuple(plan["force_coefficients_no_half_kcal_mol_A2"]),
    )
    matrix = cross_bias_energies(feature_arrays, old_biases + [joint])
    assert matrix.shape == (123, 139202) and np.isfinite(matrix).all()
    old_file = HERE / "before_sources/relay_umbrella_cv.py"
    spec = importlib.util.spec_from_file_location("qualification_legacy_cv", old_file)
    assert spec is not None and spec.loader is not None
    legacy = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = legacy
    spec.loader.exec_module(legacy)
    legacy_matrix = legacy.cross_bias_energies(
        feature_arrays, [legacy.RelayBiasWindow(**s["bias"]) for s in states]
    )
    assert np.array_equal(matrix[:-1], legacy_matrix)
    assert all(
        a.restraint_text() == legacy.RelayBiasWindow(**s["bias"]).restraint_text()
        for a, s in zip(old_biases, states, strict=True)
    )
    triple_error = abs(
        matrix[-1, -2:] - np.array([r["native_energy_kcal_mol"] for r in probe])
    )
    assert np.all(triple_error < 0.00011)
    assert all(r["passed"] for r in probe)
    cfg = sources["config"]
    proofs = []
    offset = 0
    for state, count, bias in zip(states, counts, old_biases, strict=True):
        matches = [p for p in sources["proofs"] if p["state_id"] == state["state_id"]]
        found = False
        for proof in matches:
            block = load_block(
                Path(proof["path"]),
                temperature=cfg["temperature_K"],
                hamiltonian=cfg["physical_hamiltonian_sha256"],
                diagnostic_columns=cfg["diagnostic_columns"],
            )
            if np.array_equal(
                block["values"][:, :3], q[offset : offset + len(block["values"])]
            ):
                parity = validate_parity(block, bias)
                np.testing.assert_array_equal(
                    matrix[len(proofs), offset : offset + len(block["values"])],
                    cross_bias_energies(
                        dict(zip(NAMES, block["values"][:, :3].T, strict=True)), [bias]
                    )[0],
                )
                proofs.append(
                    dict(
                        state_id=state["state_id"],
                        parity=parity,
                        receipt=str(proof["path"]),
                        receipt_sha256=digest(Path(proof["path"])),
                    )
                )
                found = True
                break
        assert found, state["state_id"]
        offset += int(count)
    assert len(proofs) == 122 and offset == len(q)
    independent = sum(len({tuple(v) for v in [s["bias"]["centers_A"]]}) for s in states)
    result = dict(
        qualified=True,
        old_histories=len(states),
        old_frames=len(q),
        old_counts=counts.tolist(),
        old_state_ids=[s["state_id"] for s in states],
        mixed_matrix_shape=list(matrix.shape),
        mixed_matrix_finite=True,
        mixed_matrix_sha256=hashlib.sha256(matrix.astype("<f8").tobytes()).hexdigest(),
        old_cross_bias_bitwise_equal=True,
        old_restraint_text_exact=True,
        old_native_self_energy_histories=len(proofs),
        old_native_evaluated_frames=sum(
            p["parity"]["evaluated_frames"] for p in proofs
        ),
        native_three_cv_errors_kcal_mol=triple_error.tolist(),
        native_three_cv_bias=asdict(joint),
        native_three_cv_zero_step_frames=len(probe),
        preflight_acceptance=acceptance,
        mixed_MBAR_sampling_converged=False,
        old_proofs=proofs,
        production_three_cv_frames=0,
        scope="Native cross-energy parity and unchanged legacy math; no new3CVpopulation fit",
        synthetic_bootstrap_evidence="test_relay_joint_pipeline.py::test_actual_mixed_registry_discard_and_bootstrap",
        history_count_not_merged_by_bias=independent,
    )
    (HERE / "native_matrix_acceptance.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    np.savez_compressed(
        HERE / "native_probe_cross_bias.npz",
        matrix=matrix[:, -2:],
        q=triples,
        old_counts=counts,
    )
    files = [
        LATEST / "sources.json",
        LATEST / "dataset.npz",
        PREFLIGHT / "plan.json",
        PREFLIGHT / "partial_results.json",
        PREFLIGHT / "acceptance.json",
        old_file,
        Path(__file__),
    ]
    (HERE / "native_evidence_sha256.json").write_text(
        json.dumps({str(p): digest(p) for p in files}, indent=2) + "\n"
    )
    LOGGER.info(
        "PASS matrix%s legacy exact;122native blocks;3CV errors%s",
        matrix.shape,
        triple_error.tolist(),
    )


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO)
    main()
