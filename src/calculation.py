import sys

sys.path.append("src")
from src.constants import *


def CalcGroup(Energy: float) -> int:
    for g, e in enumerate(ENERGY_GROUPS):
        group = len(ENERGY_GROUPS) - 1
        if Energy >= e:
            # Neutron in Group g
            group = g
            break
    return group


def d_nearest_surface(self):
    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c = self.x[-1] ** 2 + self.y[-1] ** 2 - R_FUEL**2
    delta = b**2 - 4 * a * c

    if delta < 0:
        print("delta cannot be negative")
        return None

    sqrt_delta = delta**0.5
    df = [(-b - sqrt_delta) / (2 * a), (-b + sqrt_delta) / (2 * a)]

    d_pos = [i for i in df if i > O_SMALL]
    if not d_pos:
        print("No valid positive distances")
        return None

    return min(d_pos)


def d_cladding_surfaces(self):
    """
    Calculate the distances to the inner and outer cladding surfaces
    from a point (x, y) with direction angle theta.
    """
    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c_in = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_IN**2
    c_out = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_OUT**2

    delta_in = b**2 - 4 * a * c_in
    delta_out = b**2 - 4 * a * c_out
    dc = []
    d_pos = []

    if delta_in >= 0:
        self.dc1 = (-b - delta_in**0.5) / (2 * a)
        dc.append(self.dc1)
        self.dc2 = (-b + delta_in**0.5) / (2 * a)
        dc.append(self.dc2)
        if delta_out >= 0:
            self.dc3 = (-b - delta_out**0.5) / (2 * a)
            dc.append(self.dc3)
            self.dc4 = (-b + delta_out**0.5) / (2 * a)
            dc.append(self.dc4)
        else:
            print("delta_out cannot be negative")
            return None
    else:
        # print("no intersection with cladding inner surface")
        self.dc1 = O_BIG
        self.dc2 = O_BIG
        if delta_out >= 0:
            self.dc3 = (-b - delta_out**0.5) / (2 * a)
            dc.append(self.dc3)
            self.dc4 = (-b + delta_out**0.5) / (2 * a)
            dc.append(self.dc4)
        else:
            print("delta_out cannot be negative")
            return None

    d_pos = [d for d in dc if d > O_SMALL]

    return min(d_pos)
