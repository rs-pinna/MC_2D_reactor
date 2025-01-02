import sys

sys.path.append("src")
from src.constants import *


def d_fuel_surfaces(self):
    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c = self.x[-1] ** 2 + self.y[-1] ** 2 - R_FUEL**2
    delta = b**2 - 4 * a * c

    if delta < 0:
        raise ValueError("delta cannot be negative")
        return None

    sqrt_delta = delta**0.5
    df = [(-b - sqrt_delta) / (2 * a), (-b + sqrt_delta) / (2 * a)]

    d_pos = [i for i in (df) if i > O_SMALL]
    if not d_pos:
        raise ValueError("No valid positive distances")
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
        dc1 = (-b - delta_in**0.5) / (2 * a)
        dc.append(dc1)
        dc2 = (-b + delta_in**0.5) / (2 * a)
        dc.append(dc2)
        if delta_out >= 0:
            dc3 = (-b - delta_out**0.5) / (2 * a)
            dc.append(dc3)
            dc4 = (-b + delta_out**0.5) / (2 * a)
            dc.append(dc4)
        else:
            raise ValueError("delta_out cannot be negative")
            return None
    else:
        # print("no intersection with cladding inner surface")
        dc1 = O_BIG
        dc.append(dc1)
        dc2 = O_BIG
        dc.append(dc2)
        if delta_out >= 0:
            dc3 = (-b - delta_out**0.5) / (2 * a)
            dc.append(dc3)
            dc4 = (-b + delta_out**0.5) / (2 * a)
            dc.append(dc4)
        else:
            raise ValueError("delta_out cannot be negative")
            return None

    d_pos = [d for d in (dc) if d > O_SMALL]

    return dc, min(d_pos)


def d_moderator_surfaces(self):
    # Check distance for nearest surface
    # ------------------------------------------
    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c_out = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_OUT**2
    delta_out = b**2 - 4 * a * c_out
    dm = []
    d_pos = []
    if delta_out >= 0:
        dm1 = (-b - delta_out**0.5) / (2 * a)
        dm.append(dm1)
        dm2 = (-b + delta_out**0.5) / (2 * a)
        dm.append(dm2)
        dm3 = (PITCH / 2 - self.x[-1]) / np.cos(self.theta_i)  #
        # distance to right boundary
        dm.append(dm3)
        dm4 = (PITCH / 2 - self.y[-1]) / np.sin(self.theta_i)  #
        # distance to top boundary
        dm.append(dm4)
        dm5 = (-PITCH / 2 - self.x[-1]) / np.cos(self.theta_i)  #
        # distance to left boundary
        dm.append(dm5)
        dm6 = (-PITCH / 2 - self.y[-1]) / np.sin(self.theta_i)  #
        # distance to bottom boundary
        dm.append(dm6)
    else:
        # print("no intersection with cladding
        # outer surface")
        dm1 = O_BIG
        dm.append(dm1)
        dm2 = O_BIG
        dm.append(dm2)
        dm3 = (PITCH / 2 - self.x[-1]) / np.cos(
            self.theta_i
        )  # distance to right boundary
        dm.append(dm3)
        dm4 = (PITCH / 2 - self.y[-1]) / np.sin(
            self.theta_i
        )  # distance to top boundary
        dm.append(dm4)
        dm5 = (-PITCH / 2 - self.x[-1]) / np.cos(
            self.theta_i
        )  # distance to left boundary
        dm.append(dm5)
        dm6 = (-PITCH / 2 - self.y[-1]) / np.sin(
            self.theta_i
        )  # distance to bottom boundary
        dm.append(dm6)

    d_pos = [i for i in (dm) if i > O_SMALL]
    dmin = min(d_pos)

    return dm, dmin
