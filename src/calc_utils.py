import sys

sys.path.append("src")
from src.constants import *


def CalcGroup(Energy : float) -> int:
    for g, e in enumerate(ENERGY_GROUPS):
        group = len(ENERGY_GROUPS)-1
        if Energy >= e:
            # Neutron in Group g
            group = g
            break
    return group
