"""Publication plots with explicit dynamic checkpoint identity."""

from nyl12_covalent.relay_pooled_sources import BASE


def publish_plot(report: dict, definitions: dict, data: dict, horizon: int) -> None:
    """Publish one uniquely named point and support panel with accurate horizons."""
    from matplotlib import pyplot as plt
    import numpy as np

    folder = BASE / "plots"
    centers = (definitions["hard"]["edges"][:-1] + definitions["hard"]["edges"][1:]) / 2
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, constrained_layout=True)
    axes[0].plot(centers, report["projections"]["hard"]["pmf"])
    axes[0].set(
        ylabel="ΔF [kcal/mol]",
        title="Global MBAR point; conditional PMF, convergence unresolved",
    )
    axes[1].semilogy(
        centers, report["projections"]["hard"]["ESS"], label="Kish weight ESS"
    )
    axes[1].plot(
        centers,
        np.asarray(
            report["projections"]["hard"]["maximum_frame_weight_fraction"], float
        ),
        label="Maximum frame fraction",
    )
    axes[1].set(xlabel="Hard progress s", ylabel="Support diagnostics")
    axes[1].legend()
    fig.suptitle(
        f"{data['independent_histories']} histories / {data['unique_bias_potentials']} biases; main {data['actual_main_horizon_ps']} ps; tail {horizon} ps; old boundary {data['cohort_horizons_ps']['boundary_prepared']} ps"
    )
    fig.savefig(
        folder
        / f"relay_attack_tail_{horizon:02d}ps_integrated_point_support_20261128.png",
        dpi=170,
    )
    plt.close(fig)


def publish_ci(
    report: dict,
    definitions: dict,
    data: dict,
    horizon: int,
    intervals: dict,
    chunk: int,
) -> None:
    """Publish conditional pointwise intervals with explicit unresolved sampling."""
    import numpy as np
    from matplotlib import pyplot as plt

    p = definitions["hard"]
    centers = (p["edges"][:-1] + p["edges"][1:]) / 2
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    ax.plot(centers, report["projections"]["hard"]["pmf"])
    ax.fill_between(
        centers,
        np.asarray(intervals["hard"]["lower_95"], float),
        np.asarray(intervals["hard"]["upper_95"], float),
        alpha=0.2,
    )
    ax.set(
        xlabel="Hard progress s",
        ylabel="ΔF [kcal/mol]",
        title=f"Integrated tail {horizon} ps; conditional pointwise 95%; blocks {chunk / 20:g} ps\nSampling convergence unresolved; main {data['actual_main_horizon_ps']} ps",
    )
    fig.savefig(
        BASE
        / "plots"
        / f"relay_attack_tail_{horizon:02d}ps_conditional_CI_{chunk}frames_20261128.png",
        dpi=170,
    )
    plt.close(fig)
