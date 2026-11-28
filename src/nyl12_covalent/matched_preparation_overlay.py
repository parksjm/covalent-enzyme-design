"""Create an explicitly generalized preparation source for a new frozen campaign."""

from __future__ import annotations

import hashlib
from pathlib import Path


def write_preparation_overlay(source: Path, destination: Path) -> dict[str, str]:
    """Replace the legacy seed guard only in a distinct, new campaign source copy.

    Args:
        source: Unmodified canonical preparation module.
        destination: New overlay path, absent or byte-identical to source.

    Returns:
        Canonical and overlay SHA256 hashes for the campaign source manifest.

    Raises:
        ValueError: Paths alias or source/destination differs from the exact
            supported legacy preparation guard.
    """
    if source.resolve() == destination.resolve() or (
        destination.exists() and source.samefile(destination)
    ):
        raise ValueError("Overlay must not replace or alias canonical source")
    original = source.read_bytes()
    if destination.exists() and destination.read_bytes() != original:
        raise ValueError("Overlay destination must be a fresh unchanged source copy")
    text = original.decode()
    guard = (
        '    if plan["seeds"] != [20261126, 20261127]:\n'
        '        raise ValueError("Fixed matched seed pair required")\n'
    )
    anchor = (
        '    """Stage both seeds from a validated exact-query precursor cache."""\n'
        "    item = candidate(plan, name)\n"
    )
    if text.count(guard) != 1 or text.count(anchor) != 1:
        raise ValueError("Canonical preparation source does not match exact guard")
    patched = (
        text.replace(guard, "")
        .replace(
            anchor,
            '    """Stage both seeds from a validated exact-query precursor cache."""\n'
            "    from nyl12_covalent.matched_comparison_plan import matched_seeds\n\n"
            "    matched_seeds(plan)\n"
            "    item = candidate(plan, name)\n",
        )
        .encode()
    )
    destination.write_bytes(patched)
    return {
        "canonical_sha256": hashlib.sha256(original).hexdigest(),
        "overlay_sha256": hashlib.sha256(patched).hexdigest(),
    }
