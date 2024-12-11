import sys

sys.path.append("src")
from src.constants import *


def CalcGroup(Energy : float) -> int:
    for g, e in enumerate(ENERGY_GROUPS):
        if Energy >= e:
            # Neutron in Group g
            group = g
            break
    return group
