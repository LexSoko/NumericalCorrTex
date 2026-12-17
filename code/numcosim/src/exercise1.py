from modules.plot_setup import set_params,set_size
from modules.Lanczos import solve
from modules.heisenberg import heisenberg_hamiltonian , heisenberg_all_sectors
import os 
import numpy as np 
from tqdm import tqdm
import matplotlib.pyplot as plt
data_path = os.path.join("..","data")
set_params()

def calculate_ground_state():
    N_list = [2,4,6,8,10,12,14,16]
    pbar = tqdm(N_list)
    energies_N = []
    for n in pbar:
        pbar.set_description(f"Starting iteration for N={n}")
        Stot , Hsect , Hsect_states = heisenberg_all_sectors(
            n,
            Jz=1,
            Jperp=1,
            periodic=True
            )
        #print(Hsect)
        Hamiltion = {
            "Stot": Stot,
            "Hsect": Hsect,
            "Hsect_states": Hsect_states
        }
        np.savez_compressed(
            os.path.join(data_path,f"Hdata_{n}.npz"),
            results=Hamiltion
        )
        Nsectors = Stot.shape[0]
        pbar.set_description(f"{Nsectors} Sectors found")
        groundstate_energies_sectors = np.zeros(Nsectors)
        
        results = {}
        for ns in range(Nsectors):
            #pbar.set_description(f"It:{ns} evaluating Sector {Stot[ns]} ")
            Hs = Hsect[ns]
            
            max_n = Hs.shape[0]
            sector = f"{Stot[ns]}"
            Energies, psi, H, H_L , P, metadata = solve(
                Hs,
                max_n=max_n
            )
            E_GS = Energies[0]
            psi_GS = psi[:,0]
            groundstate_energies_sectors[ns] = E_GS
            results[sector] = {
                "E_GS": E_GS,
                "psi_GS": psi_GS,
                "Energies": Energies,
                "psi": psi,
                "H_L": H_L,
                "P": P,
                "metadata":metadata
            }
            
            pbar.set_description(f"finished Sector {Stot[ns]} | E_GS = {E_GS:.3f}")
        np.savez_compressed(
            os.path.join(data_path,f"results_lanczos_N{n}.npz"),
            results=results
        )
        #print(groundstate_energies_sectors)
        energies_N.append([Stot,groundstate_energies_sectors])

    minimal_e_N = []
    minimal_Sector = []
    for eN in energies_N:
        print(eN)
        min_ind = np.argmin(eN[1])
        minimal_e_N.append(eN[1][min_ind])
        minimal_Sector.append(eN[0][min_ind])

    fig, ax = plt.subplots(1,1, figsize=set_size())
    ax.plot(N_list,np.array(minimal_e_N)/np.array(N_list))
    plt.show()
    return

def main():
    calculate_ground_state()

if __name__ == "__main__":
    main()