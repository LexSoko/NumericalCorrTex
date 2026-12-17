"""Compare the Neel and domain product states."""
from solver import run_dmrg
from output import axes, save, write_csv


def main():
    N, D = 30, 32
    fig, ax = axes()
    rows, histories = [], []
    for initial, label in [("neel", r"N\'eel"), ("domain", "Domain")]:
        E, _, sweeps, energies, info = run_dmrg(N, D, initial=initial)
        rows.append(info)
        histories.extend(dict(initial=initial, sweep=int(s), E=float(e),
                              E_per_site=float(e/N)) for s,e in zip(sweeps, energies))
        # Sweep zero is the exactly evaluated starting product state.
        ax.plot(sweeps, energies/N, marker="o", ms=3, label=label.replace(r"\'e", "e"))
    ax.set(xlabel="Sweep", ylabel=r"$E/(NJ)$")
    ax.legend()
    save(fig, "03_initial_states")
    write_csv("03_initial_states", rows)
    write_csv("03_sweep_history", histories)

    reference = min(r["E_per_site"] for r in rows)
    fig, ax = axes()
    for initial in ("neel", "domain"):
        subset = [r for r in histories if r["initial"] == initial]
        # Absolute distance to the best final energy, not an exact error.
        error = [max(abs(r["E_per_site"]-reference), 1e-15) for r in subset]
        ax.semilogy([r["sweep"] for r in subset], error, marker="o", ms=3,
                    label=initial.capitalize())
    ax.set(xlabel="Sweep", ylabel=r"$|E-E_{\rm best}|/(NJ)$")
    ax.legend()
    save(fig, "03_convergence")


if __name__ == "__main__":
    main()
