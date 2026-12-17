import numpy as np 
import matplotlib.pyplot as plt
import numba as nb

@nb.njit(cache=True)
def count_bits(state):
    Nbits = 0
    total_bits = np.ceil(np.log2(state+1))
    for i in range(total_bits):
        Nbits += state >> i & 1
    return Nbits

def test_countbits():
    states = np.arange(0,2**6,1, dtype=np.uint32)
    for s in states:
        Nb = count_bits(s)
        print(f"N= {Nb} | binary = {format(s,"08b")}")
#test_countbits()
@nb.njit(inline='always',cache=True)
def generate_basis(N, Stot_z):
    total_basis = np.arange(0,2**N,1, dtype=np.int32)
    basis = []
    for b in total_basis:
        stot = count_bits(b) - N/2
        if stot == Stot_z:
            basis.append(b)
    return basis

def print_basis(basis,Stot_z):
    for b in basis:
        print(f"block={Stot_z}| {format(b,"08b")}")

@nb.njit
def heisenberg_hamiltonian(
        N,
        Jz=1.0,
        Jperp=1.0,
        Stot_z=0,
        periodic=True
):
    #maybe parallelize or sparse
    basis = generate_basis(N,Stot_z)
    N_basis = len(basis)
    H = np.zeros((N_basis,N_basis))
    lookup = {}
    for i,b in enumerate(basis):
        lookup[b] = i
    N_range = N if periodic else N_range = N-1  
    for i in range(N_basis):
        b_i = basis[i]
        for n in range(N_range):
            n_next = (n+1)%N
            sz_i = (b_i >> n & 1)^(b_i >> n_next & 1)
            H[i][i] += (-2*sz_i + 1)*Jz/4

            flipped = b_i ^ (1 << n) ^ (1 << n_next) #XOR if 1 and 1 then 0 if 1 and 0 then 1
            same = (flipped >> n & 1) == (flipped >> n_next & 1)
            if not same:
                j = lookup[flipped]
                H[i][j] += Jperp/2
    return H , basis


def plot_hamiltonian(
        H, 
        figsize = (10,10)
        ):
    fig, ax = plt.subplots(1,1,figsize=figsize)
    m = ax.matshow(H, cmap="coolwarm")
    plt.colorbar(m)
    return fig

def assemble_hamiltonian(H_sectors, N):
    Nt = 2**N
    H_tot = np.zeros((Nt,Nt))
    len_last = 0
    for Hi in H_sectors:
        current = len(Hi)

        H_tot[len_last:current+len_last,len_last:current+len_last] = Hi
        len_last+=current

    return H_tot

def create_Stot_array(N):
    return np.concatenate([np.arange(-N/2,N/2,1),[N/2]])

#@nb.njit(cache=True)
def heisenberg_all_sectors(
        N,
        Jz=1.0,
        Jperp=1.0,
        periodic=True
        ):
   
    Stot = create_Stot_array(N)
    Hsect = []
    Hsect_states = []
    for sz in Stot:
        Hs, states = heisenberg_hamiltonian(
            N,
            Stot_z=sz,
            Jz=Jz,
            Jperp=Jperp,
            periodic=periodic
            )
        
        Hsect.append(Hs)
        Hsect_states.append(states)

    #Ht = assemble_hamiltonian(Hsect,N)

    #plot_hamiltonian(Ht)
    #plt.show()
    
    #Hsect = np.array(Hsect)
    #Hsect_states = np.array(Hsect_states)
    return Stot,Hsect, Hsect_states

#d = heisenberg_all_sectors(8)
