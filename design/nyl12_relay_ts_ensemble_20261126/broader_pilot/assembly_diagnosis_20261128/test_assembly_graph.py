"""Exercise connectivity rejection independently of Boltz structures."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from assembly_graph import graph_from_coordinates, native_protein_graph


def test_connected_and_disconnected() -> None:
    """Distinguish connected chain assemblies from disjoint dimers."""
    chains = {str(i): np.array([[float(i * 3), 0.0, 0.0]]) for i in range(4)}
    assert graph_from_coordinates(chains)["connected"]
    chains["3"] = np.array([[100.0, 0.0, 0.0]])
    result = graph_from_coordinates(chains)
    assert result["components"] == [["0", "1", "2"], ["3"]]
    assert not result["connected"]


@pytest.mark.parametrize(
    "chains,cutoff",
    [
        ({}, 4.5),
        ({"A": np.zeros((1, 3))}, 0),
        ({"A": np.zeros((0, 3))}, 4.5),
        ({"A": np.zeros((2, 2))}, 4.5),
        ({"A": np.full((1, 3), np.nan)}, 4.5),
    ],
)
def test_invalid_coordinates(chains: dict, cutoff: float) -> None:
    """Reject absent or malformed input explicitly."""
    with pytest.raises(ValueError):
        graph_from_coordinates(chains, cutoff)


@pytest.mark.skipif(
    importlib.util.find_spec("gemmi") is None,
    reason="Native Boltz parser environment required",
)
def test_missing_native_chains(tmp_path: Path) -> None:
    """Reject incomplete native protein chain inventory."""
    source = tmp_path / "single.pdb"
    source.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\nEND\n"
    )
    with pytest.raises(ValueError, match="eight"):
        native_protein_graph(source)
