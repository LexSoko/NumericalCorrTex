"""Validate DMRG against Lanczos on ten sites."""

from solver import run_dmrg, lanczos_reference
from output import axes, save, write_csv


def main():
    N = 10
    E_exact = lanczos_reference(N)
    rows = []
    dims = [2, 4, 8, 16, 32]
    for D in dims:
        E, _, _, _, info = run_dmrg(N, chi=D)
        rows.append(dict(**info, E_lanczos=E_exact,
                         absolute_error=abs(E-E_exact)))
    write_csv("01_lanczos_comparison", rows)
    fig, ax = axes()
    ax.plot(dims, [r["E_per_site"] for r in rows], "o-", label="DMRG")
    ax.axhline(E_exact/N, color="black", ls="--", label="Lanczos")
    ax.set(xlabel=r"Maximum bond dimension $D$", ylabel=r"$E_0/(NJ)$",
           xscale="log")
    ax.set_xticks(dims, labels=dims)
    ax.legend()
    save(fig, "01_lanczos_comparison")
    print(f"Lanczos = {E_exact:.12f}; final DMRG = {rows[-1]['E']:.12f}")


if __name__ == "__main__":
    main()
