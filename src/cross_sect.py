import numpy as np

import sys

sys.path.append("src")
from src.constants import *

def CrossSections(Energy: float, region: int) -> list:
    # =========================================================#
    # Energy Group identification   #
    # =========================================================#
    #group = CalcGroup(Energy)

    # =========================================================#
    # Cross Sections #
    # =========================================================#
    # Unit is 1/cm
    sig_f = np.interp(Energy, ENERGY_GROUPS, SIGMA_F[:,region])
    sig_c = np.interp(Energy, ENERGY_GROUPS, SIGMA_C[:,region])
    sig_s = np.interp(Energy, ENERGY_GROUPS, SIGMA_S[:,region])
    sig_t = sig_f + sig_c + sig_s
    sig = [sig_f, sig_c, sig_s, sig_t]

    return sig
