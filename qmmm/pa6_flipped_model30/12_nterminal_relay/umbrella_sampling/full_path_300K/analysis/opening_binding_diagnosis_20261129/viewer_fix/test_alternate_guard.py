"""Verify real same-interpreter startup and optional future failure cleanup."""

from pathlib import Path
import subprocess

from movie_checks import full_tcl

SOURCE = Path(__file__).resolve().parent
CURRENT = SOURCE.parents[2] / "vmd_progress/current"


def test_published_default_all_default_same_interpreter(tmp_path: Path) -> None:
    """The actual immutable published scripts initialize frames 29, 0, and 29."""
    output = tmp_path / "sequential.log"
    full_tcl(CURRENT, SOURCE / "test_neb_us_movie_loading.py", output, 19967, 2752)
    driver = output.with_suffix(".tcl")
    driver.write_text(
        driver.read_text().replace(
            "puts FULL_VIEWER_TCL_OK",
            f"""
if {{$::mock::frame != 29}} {{error {{First default not29}}}}
source {{{CURRENT / "view_all_samples.vmd"}}}
if {{$::mock::frame != 0}} {{error {{All samples not0}}}}
source {{{CURRENT / "view_path.vmd"}}}
if {{$::mock::frame != 29}} {{error {{Second default not29}}}}
puts SEQUENCE_29_0_29_OK
""",
        )
    )
    result = subprocess.run(
        ["tclsh", str(driver)], capture_output=True, text=True, check=True
    )
    assert "SEQUENCE_29_0_29_OK" in result.stdout
