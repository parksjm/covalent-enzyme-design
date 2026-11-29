"""Evaluate source-native eight-protein-chain assembly contact connectivity."""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree


def graph_from_coordinates(
    chains: dict[str, np.ndarray], cutoff: float = 4.5
) -> dict[str, Any]:
    """Compute heavy-atom contact graph and connected components.

    Args:
        chains: Nonempty per-chain arrays containing heavy-atom Cartesian coordinates.
        cutoff: Distance in Angstrom defining a direct interchain contact.

    Returns:
        Contact counts, minimum distances, connected components, and connectivity.

    Raises:
        ValueError: A chain is empty or its coordinate array is invalid.
    """
    if not chains or cutoff <= 0:
        raise ValueError("Require chains and positive contact cutoff")
    for xyz in chains.values():
        if (
            xyz.ndim != 2
            or xyz.shape[1] != 3
            or not len(xyz)
            or not np.isfinite(xyz).all()
        ):
            raise ValueError("Require finite nonempty N-by-3 chain coordinates")
    neighbors = {name: set() for name in chains}
    edges = []
    for a, b in itertools.combinations(chains, 2):
        tree = cKDTree(chains[b])
        nearest, _ = tree.query(chains[a])
        contacts = sum(
            len(js) for js in cKDTree(chains[a]).query_ball_tree(tree, cutoff)
        )
        edges.append(
            dict(
                chain_a=a,
                chain_b=b,
                heavy_contacts=contacts,
                minimum_distance=float(nearest.min()),
            )
        )
        if contacts:
            neighbors[a].add(b)
            neighbors[b].add(a)
    components = []
    unseen = set(chains)
    while unseen:
        pending = [min(unseen)]
        component = set()
        while pending:
            node = pending.pop()
            if node not in component:
                component.add(node)
                pending.extend(neighbors[node] - component)
        unseen -= component
        components.append(sorted(component))
    return dict(
        cutoff_angstrom=cutoff,
        edges=edges,
        components=components,
        connected=len(components) == 1,
    )


def native_protein_graph(source: Path) -> dict[str, Any]:
    """Return contact connectivity for exactly native chains A through H.

    Args:
        source: Unmodified native Boltz mmCIF prediction.

    Returns:
        Heavy-atom contact graph, including disconnected chain groups.

    Raises:
        ValueError: Native chains A through H are not all present.
    """
    import gemmi

    model = gemmi.read_structure(str(source))[0]
    chains = {
        c.name: np.asarray(
            [[a.pos.x, a.pos.y, a.pos.z] for r in c for a in r if a.element.name != "H"]
        )
        for c in model
        if c.name in "ABCDEFGH"
    }
    if set(chains) != set("ABCDEFGH"):
        raise ValueError("Require exactly eight named native protein chains A-H")
    return graph_from_coordinates(chains)
