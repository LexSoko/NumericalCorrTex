# Section 5.5 — DMRG exercises

All exercises use the antiferromagnetic spin-1/2 Heisenberg chain, J=1,
open boundaries, finite MPS, and conserved total Sz. TeNPy handles the
two-site DMRG sweeps and MPO contractions. Each calculation starts from
a fresh product state.

## Run
Activate your existing project virtual environment first, then:

    python -m pip install -r requirements.txt
    python run_all.py

Or run a single exercise:

    python exercise_1.py
    python exercise_2.py
    python exercise_3.py
    python exercise_4.py

No changes to system PATH are needed. Python 3.11 or 3.12 recommended.
The calculations were run with TeNPy 1.1.1.

## Plotting
The plotting module uses the requested color cycle, line styles,
Computer Modern fonts, font sizes, rounded line caps and golden-ratio
report width. LaTeX rendering defaults to enabled. If your TeX
installation causes an error, in Windows CMD run:

    set DMRG_USETEX=0
    python run_all.py

In PowerShell:

    $env:DMRG_USETEX = "0"
    python run_all.py

The supplied PDF and PNG figures were generated in this fallback mode
because the execution environment lacked a working latex.fmt. The
fallback uses Computer Modern mathtext and serif fonts.

## Files
- solver.py: create_model, initial_spins, run_dmrg, sparse Lanczos reference.
- plot_setup.py: shared Matplotlib settings.
- output.py: figure and CSV helpers.
- exercise_1.py: N=10 benchmark against sparse Lanczos/ARPACK.
- exercise_2.py: N=30; bond dimension and SVD threshold; actual D.
- exercise_3.py: N=30, D=32; Neel vs domain product states.
- exercise_4.py: N=10..100, D=64; Sz=0 vs Sz=-1 lowest states.
- plots/: PDFs, PNGs, CSV numerical data and convergence diagnostics.

## Important details
- The Lanczos reference is SciPy eigsh (ARPACK) on the same Hamiltonian;
  replace lanczos_reference with your own solver if your lecturer
  requires your previous implementation.
- chi_max is an upper bound; svd_min may reduce the actual bond dimension.
- max_trunc_err=None prevents the deliberate low-D experiments from
  aborting on large discarded weights. Warnings are expected and the
  maximum/final-sweep truncation errors are recorded.
- TeNPy reports intermediate sweep energy estimates; the final output
  energy is recomputed from the canonicalized, truncated MPS.
- 'converged' refers to the engine sweep convergence criterion, not
  convergence with respect to bond dimension or system length.
- Exercise 3 uses the same solver settings for both starts. Sweep count
  and wall time depend on tolerance, machine, mixer and numerical details.
- In exercise 4, Delta E = E_min(Sz=-1) - E_min(Sz=0); this finds the
  lowest spin-carrying excitation, not an arbitrary excited state.
- The infinite-chain Bethe ansatz energy per site is 1/4 - ln(2).
  An open finite chain has a boundary correction.
- Figures use E/(NJ) with J=1; if changing J, divide energies by J as well.
