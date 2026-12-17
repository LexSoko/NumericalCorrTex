"""Finite-size ground-state energy and the lowest spin-excitation gap."""
import numpy as np
from solver import run_dmrg
from output import axes, save, write_csv


def main():
    lengths = [10, 20, 30, 40, 60, 80, 100]
    D = 64
    rows, diagnostics = [], []
    for N in lengths:
        row, info = solve_length(N, D)
        rows.append(row)
        diagnostics.extend(info)
    plot_results(rows, diagnostics)


def solve_length(N, D=64):
    E0, _, _, _, info0 = run_dmrg(N, D, Sz=0)
    E1, _, _, _, info1 = run_dmrg(N, D, Sz=-1)
    gap = E1-E0
    return (dict(N=N, E0=E0, E1=E1, E0_per_site=E0/N,
                 E1_per_site=E1/N, gap=gap, gap_times_N=gap*N),
            [info0, info1])


def plot_results(rows, diagnostics):
    lengths = [r["N"] for r in rows]
    write_csv("04_spin_excitation", rows)
    write_csv("04_dmrg_diagnostics", diagnostics)

    fig, ax = axes()
    ax.plot(lengths, [r["E0_per_site"] for r in rows], marker="o",
            label=r"$S^z_{\rm tot}=0$")
    ax.plot(lengths, [r["E1_per_site"] for r in rows], marker="s",
            label=r"$S^z_{\rm tot}=-1$")
    ax.axhline(0.25-np.log(2), color="black", ls=":", label="Bethe ansatz")
    ax.set(xlabel=r"Chain length $N$", ylabel=r"$E/(NJ)$")
    ax.legend()
    save(fig, "04_energy_density")

    fig, ax = axes()
    ax.plot(lengths, [r["gap"] for r in rows], marker="o")
    ax.set(xlabel=r"Chain length $N$", ylabel=r"$\Delta E/J$")
    ax.set_ylim(bottom=0)
    save(fig, "04_spin_gap")

    fig, ax = axes()
    ax.plot([1/n for n in lengths], [r["gap"] for r in rows], marker="o")
    ax.set(xlabel=r"$1/N$", ylabel=r"$\Delta E/J$")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    save(fig, "04_spin_gap_scaling")


if __name__ == "__main__":
    main()
