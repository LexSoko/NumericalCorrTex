import numba as nb 
import numpy as np 
from numpy.typing import NDArray

@nb.njit
def init_first_vec(
    H:NDArray[np.float64]
    ):
    dim = H.shape[0]
    x_0 = np.random.randn(dim).astype(H.dtype)
    x_0 /= np.linalg.norm(x_0) 
    return x_0

@nb.njit
def normloop(vec:NDArray[np.float64])->np.float64:
    squared = 0.0
    for i in range(vec.shape[0]):
        squared += vec[i]*vec[i]
    norm = np.sqrt(squared)
    return norm

@nb.njit
def normnp(vec:NDArray[np.float64])->np.float64:
    return np.linalg.norm(vec)

@nb.njit
def scalenp(
    a:np.float64,
    vec:NDArray[np.float64]
    )-> NDArray[np.float64]:
    return a*vec

@nb.njit
def dotnp(
    x1:NDArray[np.float64],
    x2:NDArray[np.float64]
    )-> np.float64:
    return np.vdot(x1,x2)

@nb.njit
def matvecnp(
    H: NDArray[np.float64],
    x: NDArray[np.float64]
    ) -> NDArray[np.float64]:
    return H @ x


@nb.njit
def lanczos_init(
    H:np.ndarray,
    x_0_guess:bool = False,
    x_0_g:np.ndarray = np.array([0,0,0], dtype=np.float64)
    ):
    if x_0_guess:
        x_0 = x_0_g
    else:
        x_0 = init_first_vec(H)
    
    H_x0 = matvecnp(
        H,
        x_0
        )
    e_0 = dotnp(
        x_0,
        H_x0
        )
    
    x_1_tilde = H_x0 - scalenp(e_0,x_0)
    x_1_tilde_norm = normnp(x_1_tilde)

    if x_1_tilde_norm <= 1e-14:
        return x_0.reshape(1, -1)

    x_1 = scalenp(
        1/x_1_tilde_norm,
        x_1_tilde
        )
    x_starting = np.vstack((x_0, x_1))

    return x_starting

@nb.njit
def lanczos_step(
    H: NDArray[np.float64],
    x_n: NDArray[np.float64],
    x_prev: NDArray[np.float64]
    ):
    H_xn = matvecnp(
        H,
        x_n
    )
    e_n = dotnp(
        x_n,
        H_xn
    )
    k_n = dotnp(
        x_prev,
        H_xn
    ) 
    x_next_t = H_xn - scalenp(e_n,x_n) - scalenp(k_n,x_prev)
    x_next_norm = normnp(x_next_t)
    if x_next_norm <= 1e-14:
        return x_next_t

    x_next = scalenp(
        1/x_next_norm,
        x_next_t
        )

    return x_next

@nb.njit
def create_reduced_H(
    H:NDArray[np.float64],
    x_0_guess:bool = False,
    x_0:np.ndarray = np.array([0,0,0], dtype=np.float64),
    n_vecs:np.int32 = 5
    ):
    dim = H.shape[0]
    n_vectors = min(int(n_vecs), dim)

    if x_0_guess:
        x_0 = np.asarray(x_0, dtype=H.dtype)
        x_0 = x_0 / np.linalg.norm(x_0)
        H_x0 = matvecnp(H, x_0)
        e_0 = dotnp(x_0, H_x0)
        x_1_tilde = H_x0 - scalenp(e_0, x_0)
        x_1_norm = normnp(x_1_tilde)
        if x_1_norm > 1e-14:
            x_starting = np.vstack((x_0, scalenp(1 / x_1_norm, x_1_tilde)))
        else:
            x_starting = x_0.reshape(1, -1)
    else:
        x_starting = lanczos_init(H, False, x_0)

    basis = np.empty((n_vectors, dim), dtype=H.dtype)
    basis[0] = x_starting[0]
    stored = 1

    if n_vectors > 1 and x_starting.shape[0] > 1:
        basis[1] = x_starting[1]
        stored = 2

    for n in range(2, n_vectors):
        if stored < 2:
            break
        next_vec = lanczos_step(H, basis[n-1], basis[n-2])

        for reorth in range(2):
            for j in range(n):
                coeff = dotnp(basis[j], next_vec)
                next_vec = next_vec - scalenp(coeff, basis[j])

        next_norm = normnp(next_vec)
        if next_norm <= 1e-14:
            break
        basis[n] = scalenp(1 / next_norm, next_vec)
        stored = n + 1

    P = basis[:stored].T
    H_L = P.conj().T @ H @ P
    return H_L, P


def solve(
        H,
        x_0_guess:bool = False,
        x_0:NDArray[np.float64] = np.array([0,0,0], dtype=np.float64),
        min_n = 5,
        max_n = 10,
        tol=1e-8,
        verbose=True,
        ):
    metadata = {
        "tol": tol,
        "residuals": np.array([0]),
        "n_hist": np.array([1])
    }
    
    dim = H.shape[0]
    if dim == 1:
        return (
            np.array([H[0, 0].real]),
            np.ones((1, 1), dtype=H.dtype),
            H,
            H.copy(),
            np.eye(1, dtype=H.dtype),
            metadata
        )
    n_limit = min(max_n, dim)

    if isinstance(min_n, int):
        n = min(max(int(min_n), 1), n_limit)
    else:
        n = n_limit

    residual = np.inf
    
    residual_hist = []
    n_hist = []
    while n <= n_limit:
        n_hist.append(n)
        H_L, P = create_reduced_H(
            H=H,
            x_0_guess=x_0_guess,
            x_0=x_0,
            n_vecs=n
        )
        eigenvalues, eigenvectors = np.linalg.eigh(H_L)
        Energies = eigenvalues
        psi = P @ eigenvectors
        E_GS = eigenvalues[0]
        psi_GS = P @ eigenvectors[:,0]
        psi_GS = psi_GS / np.linalg.norm(psi_GS)

        residual = float(np.linalg.norm(H @ psi_GS - E_GS * psi_GS))
        residual_full = np.linalg.norm(
            H @ psi - psi * Energies,
            axis=0
        )
        residual_hist.append(residual_full)
        if residual <= tol:
            break

        x_0_guess = True
        x_0 = psi_GS
        if n >= n_limit:
            break
        n = min(n + 3, n_limit)

    Energies = eigenvalues
    psi = P @ eigenvectors

    metadata["residuals"] = np.array(residual_hist)
    metadata["n_hist"] = np.array(n_hist)
    return Energies, psi, H, H_L, P, metadata
