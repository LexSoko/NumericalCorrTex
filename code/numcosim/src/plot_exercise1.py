from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea

from modules.heisenberg import assemble_hamiltonian
from modules.plot_setup import set_params, set_size


DATA_PATH = Path(__file__).resolve().parents[1] / "data"
PLOT_PATH = Path(__file__).resolve().parents[1] / "plots" / "exercise1"
MAX_HAMILTONIAN_N = 10
MAX_BASIS_STATES = 10
FRACTION = 0.7
GOLDEN_RATIO = (np.sqrt(5) - 1) / 2
FRACTION_TAG = f"f{FRACTION:g}".replace(".", "p")


def figure_size(square=False):
    ratio = 1 if square else GOLDEN_RATIO
    return set_size(fraction=FRACTION, ratio=ratio)


def plot_name(name):
    return f"{name}_{FRACTION_TAG}"


def hamiltonian_colormap():
    return LinearSegmentedColormap.from_list(
        "black_center_vivid",
        [
            (0.0, "#1838ff"),
            (0.35, "#00cfff"),
            (0.495, "#050505"),
            (0.505, "#050505"),
            (0.65, "#ffe600"),
            (1.0, "#ff2511"),
        ],
    )


def load_results():
    files = sorted(
        DATA_PATH.glob("results_lanczos_N*.npz"),
        key=lambda path: int(path.stem.rsplit("N", 1)[1]),
    )
    if not files:
        raise FileNotFoundError(f"No Lanczos results found in {DATA_PATH}")

    data = []
    for result_file in files:
        N = int(result_file.stem.rsplit("N", 1)[1])
        hamiltonian_file = DATA_PATH / f"Hdata_{N}.npz"
        if not hamiltonian_file.exists():
            raise FileNotFoundError(f"Missing Hamiltonian data file: {hamiltonian_file}")

        with np.load(result_file, allow_pickle=True) as saved:
            results = saved["results"].item()
        with np.load(hamiltonian_file, allow_pickle=True) as saved:
            hamiltonian_data = saved["results"].item()

        data.append((N, results, hamiltonian_data))
    return data


def get_ground_state_result(results):
    sector = min(
        results,
        key=lambda key: float(results[key]["E_GS"]),
    )
    return sector, results[sector]


def save_figure(fig, name):
    PLOT_PATH.mkdir(parents=True, exist_ok=True)
    fig.savefig(PLOT_PATH / f"{name}.png", dpi=300)
    plt.close(fig)


def plot_energy(data):
    lengths = []
    energies = []
    for N, results, _ in data:
        _, ground = get_ground_state_result(results)
        lengths.append(N)
        energies.append(float(ground["E_GS"]))

    fig, ax = plt.subplots(figsize=figure_size())
    ax.plot(lengths, np.asarray(energies) / np.asarray(lengths), marker="o")
    ax.set_xlabel(r"Chain length $N$")
    ax.set_ylabel(r"Ground-state energy density $E_0/(NJ)$")
    ax.set_title("Periodic spin-$1/2$ Heisenberg chain")
    ax.grid(alpha=0.3)
    save_figure(fig, plot_name("energy_density_vs_length"))


def plot_hamiltonians(data):
    for N, results, hamiltonian_data in data:
        if N > MAX_HAMILTONIAN_N:
            continue

        H = assemble_hamiltonian(hamiltonian_data["Hsect"], N)
        limit = float(np.max(np.abs(H)))
        _, ground = get_ground_state_result(results)
        energy_density = float(ground["E_GS"]) / N
        fig, ax = plt.subplots(figsize=figure_size(square=True))
        image = ax.imshow(
            H,
            cmap=hamiltonian_colormap(),
            norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit),
            interpolation="nearest",
            aspect="equal",
        )
        ax.set_xlabel("Basis-state index")
        ax.set_ylabel("Basis-state index")
        ax.set_title(
            rf"Assembled Hamiltonian, $N={N}$" "\n"
            rf"$E_0/(NJ)={energy_density:.5f}$"
        )
        fig.colorbar(image, ax=ax, label=r"$H_{ij}/J$")
        save_figure(fig, plot_name(f"hamiltonian_N{N}"))


def plot_lowest_three_residuals(data):
    lengths = [N for N, _, _ in data]
    residuals_by_state = [[] for _ in range(3)]
    tolerances = []

    for _, results, _ in data:
        _, ground = get_ground_state_result(results)
        residuals = np.asarray(ground["metadata"]["residuals"], dtype=float)
        tolerances.append(float(ground["metadata"]["tol"]))
        for state_index in range(3):
            if state_index < residuals.size:
                residuals_by_state[state_index].append(
                    max(residuals[state_index], np.finfo(float).tiny)
                )
            else:
                residuals_by_state[state_index].append(np.nan)

    fig, ax = plt.subplots(figsize=figure_size())
    for state_index, residuals in enumerate(residuals_by_state, start=1):
        ax.plot(lengths, residuals, marker="o", label=rf"State ${state_index}$")
    ax.axhline(
        tolerances[0],
        color="black",
        linestyle="--",
        label=rf"Tolerance ${tolerances[0]:.0e}$",
    )
    ax.set_yscale("log")
    ax.set_xlabel(r"Chain length $N$")
    ax.set_ylabel("Final residual")
    ax.set_title("Final residuals of the lowest three states")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    save_figure(fig, plot_name("lowest_three_final_residuals_vs_length"))


def plot_ground_state_residual(data):
    lengths = []
    residuals = []
    tolerances = []
    for N, results, _ in data:
        _, ground = get_ground_state_result(results)
        final_residual = np.asarray(ground["metadata"]["residuals"], dtype=float)[0]
        lengths.append(N)
        residuals.append(max(final_residual, np.finfo(float).tiny))
        tolerances.append(float(ground["metadata"]["tol"]))

    fig, ax = plt.subplots(figsize=figure_size())
    ax.plot(lengths, residuals, marker="o", label="Ground-state residual")
    ax.axhline(
        tolerances[0],
        color="black",
        linestyle="--",
        label=rf"Tolerance ${tolerances[0]:.0e}$",
    )
    ax.set_yscale("log")
    ax.set_xlabel(r"Chain length $N$")
    ax.set_ylabel("Final ground-state residual")
    ax.set_title("Final ground-state residual versus system size")
    ax.legend()
    ax.grid(alpha=0.3, which="both")
    save_figure(fig, plot_name("ground_state_final_residual_vs_length"))


def is_neel_state(state, N):
    return all(
        ((int(state) >> site) & 1)
        != ((int(state) >> ((site + 1) % N)) & 1)
        for site in range(N)
    )


def plot_ground_state_contributions(N, results, hamiltonian_data):
    sector_key, result = get_ground_state_result(results)
    sector = float(sector_key)
    sector_index = int(np.flatnonzero(hamiltonian_data["Stot"] == sector)[0])
    basis = np.asarray(hamiltonian_data["Hsect_states"][sector_index])
    psi = np.asarray(result["psi_GS"])
    probabilities = np.abs(psi) ** 2
    if basis.size != probabilities.size:
        raise ValueError(
            f"N={N}: basis has {basis.size} states but the ground-state vector "
            f"has {probabilities.size} components"
        )

    selected = np.argsort(probabilities)[::-1][:MAX_BASIS_STATES]
    selected_basis = basis[selected]
    selected_probabilities = probabilities[selected] * 100
    colors = [
        "#009E73" if is_neel_state(state, N) else "#0072B2"
        for state in selected_basis
    ]
    y = np.arange(selected.size)

    fig, ax = plt.subplots(figsize=figure_size())
    ax.barh(y, selected_probabilities, color=colors)
    ax.set_yticks(y, [""] * selected.size)
    ax.invert_yaxis()
    ax.set_xlabel("Basis-state probability (percent)")
    ax.set_xlim(0, max(float(np.max(selected_probabilities)) * 1.3, 1))
    for index, probability in enumerate(selected_probabilities):
        ax.text(
            probability + max(float(np.max(selected_probabilities)) * 0.02, 0.1),
            index,
            f"{probability:.2f}\\%",
            va="center",
        )
    ax.legend(
        handles=[
            Patch(facecolor="#009E73", label="Néel configuration"),
            Patch(facecolor="#0072B2", label="Other configuration"),
        ],
        loc="lower right",
    )

    for row, state in zip(y, selected_basis):
        spin_items = [
            TextArea(
                "↑" if (int(state) >> site) & 1 else "↓",
                textprops={
                    "color": "#D55E00" if (int(state) >> site) & 1 else "#0072B2",
                    "fontsize": 11,
                },
            )
            for site in range(N)
        ]
        spin_label = HPacker(children=spin_items, align="center", pad=0, sep=0)
        annotation = AnnotationBbox(
            spin_label,
            (0, row),
            xycoords=("axes fraction", "data"),
            box_alignment=(1, 0.5),
            xybox=(-5, 0),
            boxcoords="offset points",
            frameon=False,
            annotation_clip=False,
        )
        ax.add_artist(annotation)

    save_figure(fig, plot_name(f"ground_state_contributions_N{N}"))


def plot_all_ground_state_contributions(data):
    for N, results, hamiltonian_data in data:
        plot_ground_state_contributions(N, results, hamiltonian_data)


def main():
    set_params(fontsize=11, legendfontsize=10)
    data = load_results()
    plot_energy(data)
    plot_hamiltonians(data)
    plot_lowest_three_residuals(data)
    plot_ground_state_residual(data)
    plot_all_ground_state_contributions(data)


if __name__ == "__main__":
    main()
