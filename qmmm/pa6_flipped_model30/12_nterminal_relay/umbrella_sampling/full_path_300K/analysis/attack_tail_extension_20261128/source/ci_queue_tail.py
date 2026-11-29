"""Sequential milestone CI queue, after the already-running frozen80 calculation."""

from __future__ import annotations
import json
import time
from pathlib import Path
import numpy as np
from tail_collect import WORK

from tail_collect import actual_gate
from watch_tail import journal, verify
from nyl12_covalent.relay_pooled_estimator import point, paired_bootstrap
from nyl12_covalent.relay_pooled_analysis import write


def wait_file(path: Path, deadline: float) -> None:
    """Wait for a completed upstream file within the queue's explicit bound."""
    while not path.exists():
        if time.monotonic() > deadline:
            raise TimeoutError("Authorized72h uncertainty queue limit")
        time.sleep(300)


def main() -> None:
    """Fit only initial two-block and final five-block boundary milestones."""
    deadline = time.monotonic() + 72 * 3600
    upstream = (
        WORK.parent
        / "support_refresh_20261128_evening/pooled80_uncertainty/warmstart_overlay_001/queue_job/status.json"
    )
    journal(
        "intent",
        "Wait for existing warm integrated_attack_tail CI queue before integrated tail CI",
    )
    while True:
        if upstream.exists():
            status = json.loads(upstream.read_text())
            code = status.get("exit_status")
            if code is not None:
                if code != 0:
                    raise RuntimeError(
                        "Existing CI queue failed; explicit review required"
                    )
                break
        if time.monotonic() > deadline:
            raise TimeoutError("Authorized72h upstream queue limit")
        time.sleep(300)
    journal(
        "outcome",
        "Existing warm integrated_attack_tail queue complete; integrated tail CI released",
    )
    for horizon in (15, 30):
        request = WORK / f"ci_request_newcohorts{horizon:02d}ps.json"
        wait_file(request, deadline)
        verify()
        folder = Path(json.loads(request.read_text())["checkpoint"])
        journal(
            "intent",
            f"Fit200paired globalMBAR bootstrap draws each5/2.5ps for integrated_attack_tail newcohorts{horizon}ps",
        )
        sources = json.loads((folder / "sources.json").read_text())
        cached = np.load(folder / "weights.npz")
        if not actual_gate(cached["counts"]):
            raise ValueError("Actual retained count gate fails")
        data = dict(
            sources, q=cached["q"], counts=cached["counts"], bootstrap_eligible=True
        )
        result, projections, reduced, weights = point(data)
        np.testing.assert_allclose(weights, cached["logweights"], rtol=0, atol=1e-9)
        for chunk in (100, 50):
            report = paired_bootstrap(
                reduced,
                data["counts"],
                projections,
                chunk=chunk,
                replicates=200,
                workers=2,
                initial_f_k=np.asarray(result["f_k"]),
            )
            write(folder / f"bootstrap_{chunk}frames.json", report)
            from tail_plot import publish_ci

            publish_ci(result, projections, data, horizon, report, chunk)
        write(
            folder / "uncertainty_acceptance.json",
            dict(
                process_complete=True,
                actual_main_horizon_ps=sources["actual_main_horizon_ps"],
                cohort_horizons_ps=sources["cohort_horizons_ps"],
                minimum5ps_blocks=int(data["counts"].min() // 100),
                exact_weight_parity=True,
                scope="Conditional pointwise95%; not simultaneous or ergodicity proof",
                sampling_converged=False,
            ),
        )
        journal(
            "outcome",
            f"Completed integrated_attack_tail conditional pointwiseCI newcohorts{horizon}ps",
        )


if __name__ == "__main__":
    main()
