"""Reproduce the angular-residual benchmark for a quadratic conformal profile."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sp


def benchmark(branch, costate):
    mass, spin, energy = 1.0, 0.9, 1.4
    radii = np.linspace(12, 8, 121)
    r, momentum, E, j = sp.symbols("r P E j")
    f = 1 - 2 * mass / r
    delta = r**2 - 2 * mass * r + spin**2
    b = 2 * mass * spin / r
    v_squared = 1 - f / E**2
    metric_factor = r**2 + spin**2 + 2 * mass * spin**2 / r + b**2 / E**2
    effective_j, running_cost = (j, 1) if branch == "t" else (j - b / E, f / E)
    H = (
        effective_j * b * v_squared / metric_factor
        + sp.sqrt(delta * v_squared / metric_factor)
        * sp.sqrt(delta * momentum**2 / r**2 + effective_j**2 / metric_factor)
        - running_cost
    )
    H_P = sp.diff(H, momentum)
    H_j = sp.diff(H, j)
    G = H_j / H_P
    variables = r, momentum, E, j
    shell = sp.lambdify(variables, H, "numpy")
    velocities = sp.lambdify(variables, (H_P, H_j, sp.diff(H, r), v_squared), "numpy")
    response_terms = sp.lambdify(
        variables,
        (E * sp.diff(H, E) + j * H_j, sp.diff(G, momentum), E * sp.diff(G, E) + j * sp.diff(G, j)),
        "numpy",
    )

    def frozen_response(radius, state):
        s, momentum_value, _, source, _, _ = state
        args = radius, momentum_value, energy, costate
        radial, azimuthal, radial_derivative, _ = velocities(*args)
        theta_h, g_momentum, theta_g = response_terms(*args)
        profile = (s / 10)**2
        on_shell = profile * (g_momentum * theta_h / radial - theta_g)
        return (
            1 / radial,
            -radial_derivative / radial,
            azimuthal / radial,
            (s / 50) * (theta_h + momentum_value * radial) / radial,
            on_shell - g_momentum * source / radial,
            on_shell,
        )

    def canonical_flow(radius, state, epsilon):
        s, canonical_momentum, _ = state
        scale = np.exp(epsilon * (s / 10)**2)
        radial, azimuthal, radial_derivative, _ = velocities(
            radius, canonical_momentum / scale, energy / scale, costate / scale
        )
        return 1 / radial, -scale * radial_derivative / radial, azimuthal / radial

    initial_momentum = brentq(lambda p: shell(12, p, energy, costate), -10, 0)
    options = dict(rtol=2e-12, atol=2e-14, method="DOP853", max_step=0.12, t_eval=radii)
    interval = 12, 8
    frozen = solve_ivp(frozen_response, interval, (0, initial_momentum, 0, 0, 0, 0), **options)
    if not frozen.success:
        raise RuntimeError(frozen.message)
    rows = []
    for epsilon in (0.04, 0.02, 0.01, 0.005, -0.01, -0.005):
        full = solve_ivp(
            canonical_flow, interval, (0, initial_momentum, 0), args=(epsilon,), **options
        )
        if not full.success:
            raise RuntimeError(full.message)
        drift = full.y[2] - frozen.y[2]
        scale = np.exp(epsilon * (full.y[0] / 10)**2)
        hp, _, _, v2 = velocities(radii, full.y[1] / scale, energy / scale, costate / scale)
        if np.max(hp) >= 0 or np.min(v2) <= 0:
            raise RuntimeError(f"Arc is not regular for {branch=}, {epsilon=}")
        rows.append((
            branch,
            epsilon,
            np.max(np.abs(drift)),
            np.max(np.abs(drift - epsilon * frozen.y[5])),
            np.max(np.abs(drift - epsilon * frozen.y[4])),
            np.min(np.abs(hp)),
            np.min(v2),
        ))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("output/quadratic_profile"),
                        help="Directory for regenerated CSV and PDF (default: %(default)s)")
    directory = parser.parse_args().output_dir
    directory.mkdir(parents=True, exist_ok=True)
    fields = ("branch", "epsilon", "frozen_error", "on_shell_error", "complete_error", "min_abs_H_P", "min_v_squared")
    series = [benchmark("t", 6.0), benchmark("tau", 2.5)]
    with (directory / "quadratic_profile_residuals.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields)
        for rows in series:
            writer.writerows(rows)

    fig, axes = plt.subplots(1, 2, figsize=(7.1, 3.3), sharey=True, layout="constrained")
    styles = [
        (2, "Frozen orbit", "#777777", "^", ":"),
        (3, "On-shell correction", "#A44018", "o", "--"),
        (4, "Complete correction", "#215A88", "s", "-"),
    ]
    for ax, rows, title in zip(axes, series, ("(a) Arrival time", "(b) Proper time"), strict=True):
        positive = [row for row in rows if row[1] > 0]
        for column, label, colour, marker, line in styles:
            ax.loglog(
                [row[1] for row in positive], [row[column] for row in positive],
                label=label, color=colour, marker=marker, linestyle=line, markersize=4,
            )
        ax.set_title(title, fontsize=11, loc="left")
        ax.set_xlabel(r"Profile amplitude $\varepsilon$")
        ax.set_xticks([0.005, 0.01, 0.02, 0.04], labels=["0.005", "0.01", "0.02", "0.04"])
        ax.tick_params(axis="x", which="minor", bottom=False, labelbottom=False)
        ax.grid(which="major", linewidth=0.45, alpha=0.3)
    axes[0].set_ylabel("Maximum angular residual (rad)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=3, frameon=False, fontsize=8)
    fig.savefig(directory / "fig_quadratic_profile.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
