
import random
import math

# add folder source to path
import sys

sys.path.append("src")

import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import maxwell
from scipy.interpolate import interp1d

from src.calc_utils import CalcGroup
from src.cross_sect import CrossSections
from src.constants import *

np.random.seed()

# =========================================================#
# Initialization #
# =========================================================#
abs_coeff = 0.04  # 0.037  # absorbing coefficient of boundary
chain = True  # chain reaction
plotting = True

Neutrons_Produced = 0  # Number of fission neutrons
interaction_point_x = []  # list for x coordinate of interaction point
interaction_point_y = []  # list for y coordinate of interaction point
FuelSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
CladSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

Fission = 0  # Number of fission interactions
nu = 0
Capture = 0  # Number of absorption interactions
Scattering = 0  # Number of scattering interactions
Leakage = 0  # Number of leaked neutrons

# =========================================================#
# Spatial and Energy Distribution of Neutrons #
# =========================================================#
Neutrons_Energy = maxwell.rvs(
size=Neutrons_Number
)  # Maxwellian Neutron Energy Distribution [MeV]
theta1 = (
2 * np.pi * np.random.random((Neutrons_Number))
)  # Angular location of initial neutron over 2pi
rnd = np.random.power(
2, size=(Neutrons_Number)
)  # Random number for radial locations(powerlaw distribution)
r = rnd * R_FUEL  # Radial locations of initial neutrons over r

# =========================================================#
# Calculations #
# =========================================================#

# save the time at this point
start_time = time.time()
i = -1
iter_limit = 2 * Neutrons_Number + 30000
while i < Neutrons_Number - 1:
i += 1
# for i in range(Neutrons_Number):  # Loop for each neutron
if i % 100 == 0:
    print("Neutron ", i)
if i > iter_limit:
    print("Iter limit reached ", i)
    print("Neutrons projected ", Neutrons_Number)
    Neutrons_Number = i
    break

# Initialize parameters
alive = 1  # Neutron life parameter
interaction = 0  # Interaction control parameter
boundary = 0  # Boundary control parameter
regionchange = 0  # Region change control parameter
surface = 0  # Surface control parameter
region = 0  # Region control parameter, [fuel,cladding,moderator]=[0,1,2]

# Initialize neutron location and energy
E = []  # list for neutron energy
E.append(Neutrons_Energy[i])
Energy = E[-1]
x = []  # list for x coordinate of neutron location
y = []  # list for y coordinate of neutron location
x.append(
    r[i] * np.cos(theta1[i])
)  # Initial x coordinate of radial neutron location
y.append(
    r[i] * np.sin(theta1[i])
)  # Initial y coordinate of radial neutron location


# Track neutron while it is alive
while alive == 1:
        # evaluate macroscopic cross sections
    sig = CrossSections(
        Energy, region
    )  # Load Cross Sections sig=[sig_f,sig_c,sig_s,sig_t]
    
    