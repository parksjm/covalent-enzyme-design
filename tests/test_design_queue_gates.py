"""Finite queue gates preserve normal negative results and reject invalid evidence."""

import pytest

from nyl12_covalent.design_native_status import COMPARISON_GATES
from nyl12_covalent.design_queue_gates import (
    activation_deadlines,
    prior_controller_ready,
    require_complete_comparison,
)


@pytest.mark.parametrize("status", ["queue_completed", "budget_expired"])
def test_prior_controller_requires_process_and_terminal(status: str) -> None:
    terminal = {"status": status}
    assert prior_controller_ready(terminal, {"exit_status": 0}, 1)
    assert not prior_controller_ready(terminal, {"exit_status": None}, 1)
    assert not prior_controller_ready(None, {"exit_status": None}, 1)


def test_failures_and_expiration_are_explicit() -> None:
    with pytest.raises(TimeoutError):
        prior_controller_ready(None, {"exit_status": None}, 0)
    with pytest.raises(RuntimeError, match="failed"):
        prior_controller_ready(None, {"exit_status": 1}, 10)
    with pytest.raises(RuntimeError, match="without terminal"):
        prior_controller_ready(None, {"exit_status": 0}, 10)
    with pytest.raises(ValueError, match="qualified"):
        prior_controller_ready({"status": "held"}, {"exit_status": 0}, 10)


def test_valid_zero_site_negative_qualifies_completed_comparison() -> None:
    require_complete_comparison(
        {**dict.fromkeys(COMPARISON_GATES, True), "tier_AB_sites": 0}
    )


@pytest.mark.parametrize("key", COMPARISON_GATES)
@pytest.mark.parametrize("value", [None, False, 1])
def test_all_seven_gates_require_true(key: str, value: object) -> None:
    with pytest.raises(ValueError):
        require_complete_comparison(
            {**dict.fromkeys(COMPARISON_GATES, True), key: value}
        )


def test_exact_activation_budgets_have_no_wait_or_renewal() -> None:
    start = 1_800_000_000.0
    activation = {
        "activated_unix": start,
        "native_deadline_unix": start + 20 * 3600,
        "overall_deadline_unix": start + 24 * 3600,
        "downstream_compute_deadline_unix": start + 24 * 3600,
    }
    native, overall = activation_deadlines(activation)
    assert native.endswith("+00:00") and overall.endswith("+00:00")
    for key, value in (
        ("activated_unix", True),
        ("activated_unix", float("nan")),
        ("activated_unix", 0),
        ("native_deadline_unix", start + 21 * 3600),
        ("downstream_compute_deadline_unix", start + 12 * 3600),
    ):
        with pytest.raises(ValueError):
            activation_deadlines({**activation, key: value})
