"""Regress native Amber plugin element metadata against the complete real scene."""

from __future__ import annotations
import ast
import json
from pathlib import Path
import re
import subprocess
import pytest
from movie_checks import full_tcl

WORK = Path(__file__).resolve().parent
BUNDLE = WORK.parent.parent / "vmd_progress/verified_all122_20261129_001"


def fixture_source(folder: Path, atoms: int) -> Path:
    """Create an old-plugin fixture whose initial physical elements are all X."""
    tree = ast.parse((WORK / "test_neb_us_movie_loading.py").read_text())
    stub = next(
        ast.literal_eval(n.value)
        for n in tree.body
        if isinstance(n, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "_VMD_STUB" for t in n.targets)
    )
    stub = stub.replace(
        'if {$field eq "element"} {return [lrepeat [llength $indices] C]}',
        'if {$field eq "element"} {set out {}; foreach i $indices {lappend out [lindex $::mock::elements $i]}; return $out}',
    )
    gate = """    if {$command eq "set" && [lindex $args 0] eq "element"} {
        set values [lindex $args 1]
        if {[llength $values] != [llength $indices]} {error {Physical element vector length mismatch}}
        foreach i $indices value $values {lset ::mock::elements $i $value}
        return
    }
"""
    stub = stub.replace(
        '    if {$command eq "setbonds" ||', gate + '    if {$command eq "setbonds" ||'
    )
    stub += f"\nset ::mock::elements [lrepeat {atoms} X]\n"
    path = folder / "old_plugin_fixture.py"
    path.write_text("_VMD_STUB = " + repr(stub) + "\n")
    return path


@pytest.mark.parametrize("case", ["verified", "missing", "wrong_length"])
def test_real_viewer_old_plugin_element_contract(tmp_path: Path, case: str) -> None:
    """Only the exact complete physical element vector repairs an X-only plugin."""
    manifest = json.loads((BUNDLE / "manifest.json").read_text())
    text = (BUNDLE / "view_path.vmd").read_text()
    match = re.search(
        r"^set physical_elements .*?\$physical_elements delete$", text, re.MULTILINE
    )
    assert match is not None
    if case == "missing":
        text = text[: match.start()] + text[match.end() :]
    elif case == "wrong_length":
        line = match.group(0)
        text = text.replace(line, line.replace("set element {", "set element {X ", 1))
    (tmp_path / "view_path.vmd").write_text(text)
    for name in ["path.parm7", "path.dcd"]:
        (tmp_path / name).symlink_to(BUNDLE / name)
    fixture = fixture_source(tmp_path, manifest["atoms"])
    if case == "verified":
        full_tcl(
            tmp_path,
            fixture,
            tmp_path / "check.log",
            manifest["atoms"],
            manifest["frames"],
        )
        assert "NYL12 DISPLAY OK" in (tmp_path / "check.log").read_text()
    else:
        with pytest.raises(subprocess.CalledProcessError) as error:
            full_tcl(
                tmp_path,
                fixture,
                tmp_path / "check.log",
                manifest["atoms"],
                manifest["frames"],
            )
        expected = (
            "Unsupported display element"
            if case == "missing"
            else "Physical element vector length mismatch"
        )
        assert expected in error.value.stderr
