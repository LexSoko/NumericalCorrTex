"""Influence of bond dimension and singular-value cutoff."""
import math
from solver import run_dmrg
from output import axes, save, write_csv


def cutoff_label(cutoff):
    return rf"$s_{{\min}}=10^{{{round(math.log10(cutoff))}}}$"


def main():
    N = 30
    dims = [2, 4, 8, 16, 32, 64]
    cutoffs = [1e-2, 1e-4, 1e-8]
    rows = []
    for cutoff in cutoffs:
        for D in dims:
            _, _, _, _, info = run_dmrg(N, D, cutoff)
            rows.append(info)
    write_csv("02_bond_dimension", rows)
    plot_results(rows)


def plot_results(rows):
    dims = sorted({r["chi"] for r in rows})
    cutoffs = sorted({r["cutoff"] for r in rows}, reverse=True)
    fig, ax = axes()
    for cutoff in cutoffs:
        subset = [r for r in rows if r["cutoff"] == cutoff]
        ax.plot(dims, [r["E_per_site"] for r in subset], marker="o",
                label=cutoff_label(cutoff))
    ax.set(xlabel=r"Maximum bond dimension $D$", ylabel=r"$E_0/(NJ)$")
    ax.set_xscale("log", base=2)
    ax.set_xticks(dims, labels=dims)
    ax.legend()
    save(fig, "02_bond_dimension")

    fig, ax = axes()
    for cutoff in cutoffs:
        subset = [r for r in rows if r["cutoff"] == cutoff]
        ax.plot(dims, [r["actual_chi"] for r in subset], marker="o",
                label=cutoff_label(cutoff))
    ax.set(xlabel=r"Maximum bond dimension $D$", ylabel=r"Actual maximum bond dimension")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log", base=2)
    ax.set_xticks(dims, labels=dims)
    ax.set_yticks(dims, labels=dims)
    ax.legend()
    save(fig, "02_actual_bond_dimension")

    # The differences become too small to see on the first plot.
    # This is a relative comparison to the best sampled MPS, not exact error.
    best = min(r["E_per_site"] for r in rows)
    fig, ax = axes()
    for cutoff in cutoffs:
        subset = [r for r in rows if r["cutoff"] == cutoff]
        # Omit zero differences rather than placing an artificial value on log axes.
        nonzero = [r for r in subset if r["E_per_site"] > best]
        ax.plot([r["chi"] for r in nonzero],
                [r["E_per_site"]-best for r in nonzero],
                marker="o", label=cutoff_label(cutoff))
    ax.set(xlabel=r"Maximum bond dimension $D$", ylabel=r"$(E_0-E_{\rm best})/(NJ)$")
    ax.set_xscale("log", base=2)
    ax.set_yscale("log")
    ax.set_xticks(dims, labels=dims)
    ax.legend()
    save(fig, "02_energy_difference")


if __name__ == "__main__":
    main()
