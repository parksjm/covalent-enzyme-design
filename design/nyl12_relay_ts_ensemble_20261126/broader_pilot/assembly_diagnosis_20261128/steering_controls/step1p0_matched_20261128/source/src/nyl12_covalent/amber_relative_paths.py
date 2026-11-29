"""Preserve Amber file identities while avoiding its 256-character argument limit."""

from __future__ import annotations

import os
from pathlib import Path

PATH_FLAGS = frozenset(("-i", "-p", "-c", "-o", "-r", "-x", "-inf", "-ref", "-e", "-v"))


def relative_amber_argv(argv: list[str], cwd: Path) -> list[str]:
    """Convert only PMEMD/Sander pathname arguments to identical relative paths.

    Args:
        argv: Exact engine argument vector, preserved for all other executables.
        cwd: Explicit engine working directory.

    Returns:
        Equivalent arguments with each engine pathname shorter than 256 bytes.

    Raises:
        ValueError: An option lacks a pathname or its relative form is too long.
    """
    if Path(argv[0]).name not in {
        "pmemd",
        "pmemd.cuda_SPFP",
        "pmemd.cuda_DPFP",
        "pmemd.cuda",
        "sander",
    }:
        return list(argv)
    result = list(argv)
    for index, item in enumerate(argv):
        if item not in PATH_FLAGS:
            continue
        if index + 1 == len(argv):
            raise ValueError(f"Missing Amber pathname after {item}")
        original = Path(argv[index + 1])
        target = original if original.is_absolute() else cwd / original
        relative = os.path.relpath(target, cwd)
        if len(os.fsencode(relative)) >= 256:
            raise ValueError(f"Amber relative pathname still too long after {item}")
        result[index + 1] = relative
    return result
