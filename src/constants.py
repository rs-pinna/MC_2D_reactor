import numpy as np


O_BIG = 1e10
O_SMALL = 1e-10

# =========================================================#
# Materials #
# =========================================================#
URAN_A = 238.02891  # Mass Number(A) of Uranium
URAN_RHO = 10.97  # g / cc

ZIRC_A = 26.981539  # Mass Number(A) of Zirconium
ZIRC_RHO = 2.70  # g / cc

WATER_A = 1.00794  # Mass Number(A) of H
WATER_RHO = 1  # g/cc


# =========================================================#
# Neutron energy groups #
# =========================================================#
# Unit is MeV
ENERGY_GROUPS = [
    3e1,  # Group0
    3e0,  # Group1
    3e-1,  # Group2
    3e-2,  # Group3
    3e-3,  # Group4
    3e-4,  # Group5
    3e-5,  # Group6
    3e-6,  # Group7
    3e-7,  # Group8
    3e-8,
]  # Group9

# =========================================================#
# Energy Dependent Macroscopic Cross Section Data #
# =========================================================#
# Unit is 1/cm
# sigma_x[EnergyGroup][Region]
# coluns are regions: fuel, cladding, moderator

# fission cross-section
SIGMA_F = np.array(
    [
        [1.05e-1, 0, 0],
        [5.96e-2, 0, 0],
        [6.02e-2, 0, 0],
        [1.06e-1, 0, 0],
        [2.46e-1, 0, 0],
        [2.50e-1, 0, 0],
        [1.07e-1, 0, 0],
        [1.28e0, 0, 0],
        [9.30e0, 0, 0],
        [2.58e1, 0, 0],
    ]
)

# capture cross-section
SIGMA_C = np.array(
    [
        [1.41e-6, 1.71e-2, 3.34e-6],
        [1.34e-3, 7.83e-3, 3.34e-6],
        [1.10e-2, 2.83e-4, 2.56e-7],
        [3.29e-2, 4.52e-6, 6.63e-7],
        [8.23e-2, 1.06e-5, 2.24e-7],
        [4.28e-2, 4.39e-6, 1.27e-7],
        [9.90e-2, 1.25e-5, 2.02e-7],
        [2.51e-1, 3.98e-5, 6.02e-7],
        [2.12e0, 1.26e-4, 1.84e-6],
        [4.30e0, 3.95e-4, 5.76e-6],
    ]
)

# scattering cross-section
SIGMA_S = np.array(
    [
        [2.76e-1, 1.44e-1, 1.27e-2],
        [3.88e-1, 1.76e-1, 7.36e-2],
        [4.77e-1, 3.44e-1, 2.65e-1],
        [6.88e-1, 2.66e-1, 5.72e-1],
        [9.38e-1, 2.06e-1, 6.69e-1],
        [1.52e0, 2.14e-1, 6.81e-1],
        [2.30e0, 2.23e-1, 6.82e-1],
        [2.45e0, 2.31e-1, 6.83e-1],
        [9.79e0, 2.40e-1, 6.86e-1],
        [4.36e1, 2.41e-1, 6.91e-1],
    ]
)


# =========================================================#
# Geometry #
# =========================================================#
R_FUEL = 0.53  # Fuel radius
R_CLAD_IN = 0.53  # Cladding inner radius
R_CLAD_OUT = 0.90  # Cladding outer radius
T_CLAD = R_CLAD_OUT - R_CLAD_IN  # Cladding thickness
PITCH = 1.837  # Cell pitch
