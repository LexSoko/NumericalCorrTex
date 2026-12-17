"""Open spin-1/2 Heisenberg chain: reusable DMRG and Lanczos solvers."""
import time
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from tenpy.models.spins import SpinChain
from tenpy.networks.mps import MPS
from tenpy.algorithms.dmrg import TwoSiteDMRGEngine


def initial_spins(N, initial="neel", Sz=0):
    
    if N < 2 or N % 2:
        raise ValueError("Use an even N >= 2.")
    if initial == "neel":
        spins = ["up", "down"] * (N // 2)
    elif initial == "domain":
        spins = ["up"] * (N // 2) + ["down"] * (N // 2)
    else:
        raise ValueError("initial must be 'neel' or 'domain'")
    if int(Sz) != Sz or abs(Sz) > N // 2:
        raise ValueError("Invalid Sz sector")
    for _ in range(abs(int(Sz))):
        old, new = ("down", "up") if Sz > 0 else ("up", "down")
        spins[spins.index(old)] = new
    return spins


def create_model(N, J=1.0):
    
    return SpinChain(dict(L=N, S=0.5, Jx=J, Jy=J, Jz=J,
                          bc_MPS="finite", bc_x="open", conserve="Sz"))


def run_dmrg(N, chi=32, cutoff=1e-10, initial="neel", Sz=0,
             J=1.0, max_sweeps=40, tol=1e-10):
    model = create_model(N, J)
    spins = initial_spins(N, initial, Sz)
    psi = MPS.from_product_state(model.lat.mps_sites(), spins, bc="finite",
                                 unit_cell_width=N)
    E_initial = float(model.H_MPO.expectation_value(psi).real)

    options = dict(
        mixer=True,
        max_sweeps=max_sweeps,
        min_sweeps=4,
        N_sweeps_check=1,
        max_E_err=tol,
        max_S_err=1e-7,
        max_trunc_err=None,
        trunc_params=dict(chi_max=chi, svd_min=cutoff, trunc_cut=None),
    )
    engine = TwoSiteDMRGEngine(psi, model, options)
    start = time.perf_counter()
    _, psi = engine.run()
    seconds = time.perf_counter() - start

  
    psi.canonical_form()
    E = float(np.real(model.H_MPO.expectation_value(psi)))
    stats = engine.sweep_stats
    sweeps = np.r_[0, np.asarray(stats["sweep"], dtype=int)]
    energies = np.r_[E_initial, np.asarray(stats["E"], dtype=float)]
    truncation = np.asarray(stats["max_trunc_err"], dtype=float)
    info = dict(N=N, chi=chi, cutoff=cutoff, initial=initial, Sz=Sz,
                E=E, E_per_site=E/N, actual_chi=max(psi.chi),
                sweeps=int(sweeps[-1]), seconds=seconds,
                converged=bool(engine.is_converged()),
                max_trunc_err=float(truncation.max()),
                last_trunc_err=float(truncation[-1]),
                norm_error=float(np.linalg.norm(psi.norm_test())))
    print(f"N={N:3d} D={chi:3d} cutoff={cutoff:.0e} {initial:6s} "
          f"Sz={Sz:+d} E={E:.12f} D_actual={info['actual_chi']:3d} "
          f"sweeps={info['sweeps']:2d} converged={info['converged']} "
          f"({seconds:.2f}s)", flush=True)
    return E, psi, sweeps, energies, info


def heisenberg(N, Sz=0, J=1.0):

    n_up = N/2 + Sz
    if not float(n_up).is_integer() or not 0 <= n_up <= N:
        raise ValueError("Invalid Sz sector")
    basis = [s for s in range(1 << N) if s.bit_count() == int(n_up)]
    index = {s: i for i, s in enumerate(basis)}
    rows, cols, data = [], [], []
    for col, state in enumerate(basis):
        diagonal = 0.0
        for i in range(N-1):
            a, b = (state >> i) & 1, (state >> (i+1)) & 1
            diagonal += J * (a-0.5) * (b-0.5)
            if a != b:
                flipped = state ^ (1 << i) ^ (1 << (i+1))
                rows.append(index[flipped])
                cols.append(col)
                data.append(J/2)
        rows.append(col)
        cols.append(col)
        data.append(diagonal)
    H = coo_matrix((data, (rows, cols)), shape=(len(basis), len(basis))).tocsr()
    return H


def lanczos_reference(N, Sz=0, J=1.0):
    
    H = heisenberg(N, Sz, J)
    if H.shape[0] == 1:
        return float(H[0, 0])
    E = eigsh(H, k=1, which="SA", tol=1e-13, return_eigenvectors=False)
    return float(E[0])
