import numpy as np
import pandas as pd
import math
import yaml 
from yaml import CLoader as Loader
import matplotlib.pyplot as plt

# need to parse the phonopy qpoints.yaml files to extract frequencies at chosen q point/s
# yamls are convenient to parse at least!
# will need to disregard the soft negative modes found in some of these configurations...
# either due to not relaxing to low enough force tol, some inherent instability (sitting at higher min of the anharmonic PES), or finite size effects

# don't need this, dyn mat eigs should already be in THz
#conversion_factor_to_THz = 15.633302

with open("./min/qpoints.yaml", 'r') as f:
    data_min = yaml.load(f, Loader=Loader)
with open("./saddle/qpoints.yaml", 'r') as f:
    data_sad = yaml.load(f, Loader=Loader)
neb_df = pd.read_csv("./neb.dat", sep=r"\s+", header=None)

bands_min = data_min["phonon"][0]["band"]
bands_sad = data_sad["phonon"][0]["band"]

# set some NONZERO threshold frequency below which phonons are excluded from the products
# ensures that acoustic modes at gamma are omitted even with numerical error
ftol = 0.05

def freq_scan(N_stop, freq_data):
    #scan through first few entries to remove the negative & acoustic modes
    for j in range(N_stop):
        freq = freq_data[j]["frequency"]
        if freq > ftol:
            break
        
    return j

# function to calculate the product of all non-negative phonon frequencies in the minimum and transition state configurations
def freq_prod(N: int, freq_data):
    N_start = freq_scan(10, freq_data)
    prod = 1
    for j in range(N_start, N):
        freq = freq_data[j]["frequency"]
        prod = prod * freq
        
    return prod

freqs_min = freq_prod(len(bands_min), bands_min)
freqs_sad = freq_prod(len(bands_sad), bands_sad)

# phonopy converts dynamical matrix eigenvals to liner frequencies, units THz
# nu0 = prod(nu_min) / prod(nu_saddle, w/o negative freq mode)
nu0 = freqs_min / freqs_sad

# calculate diffusion constant, using Vineyard pf, hop distance, activation energy, temperature
kB = 8.617333262145e-5 # eV/K
T_gamma = 300 # K
T_beta = 400 # K
T_alpha = 500 # K

# read Ea from the neb.dat
Nimgs = int(neb_df.last_valid_index())
Ea = neb_df.at[math.floor((Nimgs+1)/2),2]

# just manually insert the hop distance for now...
# could do this more smartly by reading in the index of atom with largest displacement vector in saddle mode e0 (migrating ion)
# then get the coords of that atom in both min/saddle, take diff
# and multiply by 2 assuming symmetric  path??
# or take just path length from NEB calc? dist along reaction coord
# better measure of collective displacement from one min to another
# given that nu0 calced with collective vibrational modes of entire lattice,
# should maybe use collective displacements involved in the migration
d = neb_df.at[Nimgs,1]

# convert nu0 from THz -> Hz, d from Angstrom -> cm 
nu0 = nu0 * 1e+12
d = d * 1e-8

# diffusion coefficient (to be plugged into Nernst-Einstein ionic conductivity eqn) D = nu0 * d^2 * exp(-Ea / kBT)
D_T = nu0*(d*d)*math.exp(-Ea/(kB*T_beta))

f = open("vineyard_pf.txt", 'w')
print("energy barrier Ea =", Ea, "eV", file=f)
print("migration path length d = ", d / 1e-8, "A", file=f)
print("frequency product (min) =", freqs_min, "THz", file=f)
print("frequency product (saddle) =", freqs_sad, "THz", file=f)
print("Vineyard prefactor nu0 =", nu0 / 1e+12, "THz", file=f)
print("diffusion prefactor D0 = ", nu0*d*d, "cm^2/s", file=f)
print("diffusion coefficient D(T) = ", D_T, "cm^2/s", file=f)