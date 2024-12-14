import numpy as np

import sys

sys.path.append("src")
from src.constants import *
from src.calculation import CalcGroup


def CrossSections(Energy: float, region: int) -> list:
    # =========================================================#
    # Energy Group identification   #
    # =========================================================#
    group = CalcGroup(Energy)

    # =========================================================#
    # Cross Sections #
    # =========================================================#
    # Unit is 1/cm
    sig_f = SIGMA_F[group][region]
    sig_c = SIGMA_C[group][region]
    sig_s = SIGMA_S[group][region]
    sig_t = sig_f + sig_c + sig_s
    sig = [sig_f, sig_c, sig_s, sig_t]

    return sig
