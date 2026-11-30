"""Copy source-bound local relay figures into the existing laptop plot bundle."""

from datetime import datetime
import hashlib
import json
from pathlib import Path
import shutil
from zoneinfo import ZoneInfo


def digest(path: Path) -> str:
    """Return a publication artifact digest."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atomic_copy(source: Path, target: Path) -> None:
    """Replace a local alias only after its complete temporary copy is verified."""
    temporary = target.with_suffix(target.suffix + ".next")
    shutil.copy2(source, temporary)
    if digest(source) != digest(temporary):
        raise ValueError(f"Local curated copy mismatch: {source}")
    temporary.replace(target)


def curate(latest: Path, plots: Path, intervals: Path | None = None) -> None:
    """Retain dated figures, update local aliases and commit their source record last."""
    accepted = json.loads((latest / "source_acceptance.json").read_text())
    if accepted["states"] != 174 or accepted["frames"] != 151200:
        raise ValueError("Require exact latest174/151200 source acceptance")
    date = datetime.now(ZoneInfo("America/New_York")).strftime("%Y%m%d")
    scope = "point" if intervals is None else "conditional_ci"
    pmf = latest / "point/relay_full_path"
    if intervals is not None:
        publication = json.loads((intervals / "publication.json").read_text())
        if not publication["exact_q_counts_states_equal"]:
            raise ValueError("CI publication must pass exact source equality")
        pmf = intervals / "relay_full_path_conditional_CI"
    sources = dict(
        relay_canonical_latest=pmf,
        relay_canonical_overlap_latest=latest / "ordered_overlap",
        relay_canonical_pairs_latest=latest / "point/opposite_start_comparison",
    )
    plots.mkdir(parents=True, exist_ok=True)
    files = {}
    for alias, source in sources.items():
        kind = (
            "pmf_" + scope
            if alias == "relay_canonical_latest"
            else alias.removesuffix("_latest")
        )
        for extension in ("png", "pdf"):
            original = source.with_suffix("." + extension)
            dated = plots / f"relay_canonical174_151200_{date}_{kind}.{extension}"
            if dated.exists() and digest(dated) != digest(original):
                raise ValueError(
                    f"Immutable dated publication already differs: {dated}"
                )
            if not dated.exists():
                atomic_copy(original, dated)
            target = plots / f"{alias}.{extension}"
            atomic_copy(dated, target)
            files[str(target)] = dict(
                sha256=digest(target), immutable_source=str(dated)
            )
    record = dict(
        observed_new_york=datetime.now(ZoneInfo("America/New_York")).isoformat(),
        states=174,
        frames=151200,
        interval_status=scope,
        source_manifest=str(latest / "canonical_sources.json"),
        source_manifest_sha256=digest(latest / "canonical_sources.json"),
        source_acceptance_sha256=digest(latest / "source_acceptance.json"),
        fixed_discard_once_ps=5,
        silent_drops=0,
        replacements=24,
        files=files,
        sampling_converged=False,
        scientific_acceptance=False,
        physical_activation_barrier_claim=False,
    )
    dated_record = plots / f"relay_canonical174_151200_{date}_{scope}_source.json"
    if dated_record.exists():
        raise ValueError("Immutable dated source record already exists")
    dated_record.write_text(json.dumps(record, indent=2) + "\n")
    atomic_copy(dated_record, plots / "relay_canonical_latest_source.json")
