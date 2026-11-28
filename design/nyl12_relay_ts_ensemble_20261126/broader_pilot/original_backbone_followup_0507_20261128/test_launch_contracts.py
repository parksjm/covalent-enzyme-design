"""Check exact frozen launcher parser compatibility without scientific execution."""

import argparse
import ast
import json
from pathlib import Path
import sys

import pytest

HERE = Path(__file__).resolve().parent


@pytest.mark.parametrize("index", [0, 1])
def test_msa_frozen_parser(index: int, monkeypatch: pytest.MonkeyPatch) -> None:
    """Parse the real frozen CLI declarations and verify controller output root."""
    tree = ast.parse(
        (
            HERE / "pipeline_source_snapshot/scripts/run_matched_original_boltz.py"
        ).read_text()
    )
    main = next(
        n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main"
    )
    body = []
    for node in main.body:
        body.append(node)
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "args" for t in node.targets
        ):
            break
    main.body = body + [ast.Return(value=ast.Name(id="args", ctx=ast.Load()))]
    module = ast.fix_missing_locations(ast.Module(body=[main], type_ignores=[]))
    namespace = {"argparse": argparse, "Path": Path, "__doc__": "Parser smoke test"}
    exec(compile(module, "frozen_cli", "exec"), namespace)
    argv = json.loads((HERE / "launch_commands.json").read_text())["launch_in_order"][
        index
    ]["argv"]
    monkeypatch.setattr(sys, "argv", argv[argv.index("--") + 2 :])
    args = namespace["main"]()
    assert args.stage == "search"
    assert args.output == HERE / "prediction"
    assert args.candidate == ["relay_prot101_05", "relay_prot101_07"][index]
