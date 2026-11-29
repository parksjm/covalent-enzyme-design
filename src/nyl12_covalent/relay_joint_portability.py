"""Create explicitly retargeted deployment metadata without changing MD payloads."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .neb_umbrella_campaign import digest, write_json
from .relay_targeted import verify_hashes, verify_target


def _rebase(value: Any, old: str, new: str) -> Any:
    if isinstance(value, str):
        return (
            new + value[len(old) :]
            if value == old or value.startswith(old + "/")
            else value
        )
    if isinstance(value, list):
        return [_rebase(item, old, new) for item in value]
    if isinstance(value, dict):
        return {
            _rebase(key, old, new): _rebase(item, old, new)
            for key, item in value.items()
        }
    return value


def retarget_prepared(
    source_prepared: Path,
    output_json: Path,
    old_project_root: Path,
    new_project_root: Path,
    frozen_source_manifest: dict[str, str],
) -> Path:
    """Write a new pinned deployment configuration for an explicit project root.

    Args:
        source_prepared: Immutable, verified local preparation configuration.
        output_json: New local staging path for the remote prepared.json bytes.
        old_project_root: Absolute local repository root to replace.
        new_project_root: Absolute remote repository mirror root.
        frozen_source_manifest: Absolute local snapshot files and their SHA256s;
            every production import must be represented in this snapshot.

    Returns:
        Absolute newly written deployment JSON. Native payloads remain unchanged.

    Raises:
        ValueError: Source identities or declared source root are inconsistent.
        FileExistsError: Any staged output already exists.
    """
    source_prepared = source_prepared.resolve(strict=True)
    output_json = output_json.absolute()
    for path in (
        output_json,
        output_json.with_suffix(".sha256"),
        output_json.with_name("deployment_plan.json"),
    ):
        if path.exists():
            raise FileExistsError(path)
    old, new = str(old_project_root), str(new_project_root)
    if (
        not old_project_root.is_absolute()
        or not new_project_root.is_absolute()
        or old == new
    ):
        raise ValueError("Require distinct absolute local and remote roots")
    cfg = verify_target(source_prepared, digest(source_prepared))
    verify_hashes(frozen_source_manifest)
    if any(not name.startswith(old + "/") for name in frozen_source_manifest):
        raise ValueError("Every source snapshot file must be inside local project root")
    old_sources = cfg["targets_plan"]["source_manifest"]
    cfg["external_files_sha256"] = {
        name: sha
        for name, sha in cfg["external_files_sha256"].items()
        if name not in old_sources
    }
    cfg["external_files_sha256"].update(frozen_source_manifest)
    cfg["targets_plan"]["source_manifest"] = frozen_source_manifest
    remote = _rebase(cfg, old, new)
    remote["deployment_provenance"] = dict(
        source_prepared_local_path=str(source_prepared),
        source_prepared_sha256=digest(source_prepared),
        source_target_plan_sha256=cfg["target_plan_sha256"],
        local_project_root=old,
        remote_project_root=new,
        native_payload_bytes_changed=False,
        runtime_verification_required=True,
        source_snapshot_local_sha256=frozen_source_manifest,
    )
    output_json.parent.mkdir(parents=True, exist_ok=True)
    deployed_plan = output_json.with_name("deployment_plan.json")
    write_json(deployed_plan, remote["targets_plan"])
    remote["target_plan_sha256"] = digest(deployed_plan)
    write_json(output_json, remote)
    output_json.with_suffix(".sha256").write_text(digest(output_json) + "\n")
    return output_json
