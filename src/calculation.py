import sys

sys.path.append("src")
from src.constants import *


def d_fuel_surfaces(self):

    #############
    # Grazing control
    r_i = np.sqrt(self.x[-1] ** 2 + self.y[-1] ** 2)
    if np.abs(R_FUEL - r_i) < 8 * X_STEP:
        if self.verbose:
            print("Grazing impact on fuel")
        # Ensure that the neutron is inside the region
        self.x[-1] -= 8 * X_STEP * np.sign(self.x[-1])
        self.y[-1] -= 8 * X_STEP * np.sign(self.y[-1])
        self.x[-1] = np.round(self.x[-1], decimals=self.decimals)
        self.y[-1] = np.round(self.y[-1], decimals=self.decimals)
    #############

    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c = self.x[-1] ** 2 + self.y[-1] ** 2 - R_FUEL**2
    delta = b**2 - 4 * a * c

    if delta < 0:
        raise ValueError("delta cannot be negative")

    sqrt_delta = delta**0.5
    df = [(-b - sqrt_delta) / (2 * a), (-b + sqrt_delta) / (2 * a)]

    df = np.round(df, decimals=self.decimals)
    d_pos = [i for i in (df) if i > O_SMALL]
    if not d_pos:
        raise ValueError("No valid positive distances")

    dmin = min(d_pos)

    if dmin > 2.1 * R_FUEL:
        raise ValueError("wrong distance")

    return df, dmin


def d_cladding_surfaces(self):
    """
    Calculate the distances to the inner and outer cladding surfaces
    from a point (x, y) with direction angle theta.
    """
    #######
    # Grazing control
    r_i = np.sqrt(self.x[-1] ** 2 + self.y[-1] ** 2)
    if np.abs(r_i - R_CLAD_OUT) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on outer cladding")
        # Ensure that the neutron is inside the region
        self.x[-1] -= 4 * X_STEP * np.sign(self.x[-1])
        self.y[-1] -= 4 * X_STEP * np.sign(self.y[-1])
        self.x[-1] = np.round(self.x[-1], decimals=self.decimals)
        self.y[-1] = np.round(self.y[-1], decimals=self.decimals)
    elif np.abs(r_i - R_CLAD_IN) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on inner cladding")
        # Ensure that the neutron is inside the region
        self.x[-1] += 2 * X_STEP * np.sign(self.x[-1])
        self.y[-1] += 2 * X_STEP * np.sign(self.y[-1])
        self.x[-1] = np.round(self.x[-1], decimals=self.decimals)
        self.y[-1] = np.round(self.y[-1], decimals=self.decimals)
    ###########
    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c_in = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_IN**2
    c_out = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_OUT**2

    delta_in = b**2 - 4 * a * c_in
    delta_out = b**2 - 4 * a * c_out
    dc = [0] * 4
    d_pos = []

    if delta_in >= 0:
        dc[0] = (-b - delta_in**0.5) / (2 * a)
        dc[1] = (-b + delta_in**0.5) / (2 * a)
    else:
        dc[0] = O_BIG
        dc[1] = O_BIG
    #
    if delta_out >= 0:
        dc[2] = (-b - delta_out**0.5) / (2 * a)
        dc[3] = (-b + delta_out**0.5) / (2 * a)
    else:
        raise ValueError("delta_out cannot be negative")

    dc = np.round(dc, decimals=self.decimals)
    d_pos = [d for d in (dc) if d > O_SMALL]
    dmin = min(d_pos)

    if dmin > 2.001 * R_CLAD_OUT:
        raise ValueError("wrong distance")

    return dc, dmin


def d_moderator_surfaces(self):
    # Check distance for nearest surface
    # ------------------------------------------

    #######
    # Grazing control
    r_i = np.sqrt(self.x[-1] ** 2 + self.y[-1] ** 2)
    if np.abs(r_i - R_CLAD_OUT) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on moderator")
        self.x[-1] += 4 * X_STEP * np.sign(self.x[-1])
        self.y[-1] += 4 * X_STEP * np.sign(self.y[-1])
        # self.x[-1] = np.clip(
        #    self.x[-1], -(PITCH - 4 * X_STEP) / 2, (PITCH - 4 * X_STEP) / 2
        # )
        # self.y[-1] = np.clip(
        #    self.y[-1], -(PITCH - 4 * X_STEP) / 2, (PITCH - 4 * X_STEP) / 2
        # )
        self.x[-1] = np.round(self.x[-1], decimals=self.decimals)
        self.y[-1] = np.round(self.y[-1], decimals=self.decimals)
    #
    #########

    a = 1
    b = 2 * (self.x[-1] * np.cos(self.theta_i) + self.y[-1] * np.sin(self.theta_i))
    c_out = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_OUT**2
    delta_out = b**2 - 4 * a * c_out
    dm = [0] * 6
    d_pos = []
    if delta_out >= 0:
        dm[0] = (-b - delta_out**0.5) / (2 * a)
        dm[1] = (-b + delta_out**0.5) / (2 * a)
    else:
        dm[0] = O_BIG
        dm[1] = O_BIG

    dm[2] = (PITCH / 2 - self.x[-1]) / np.cos(self.theta_i)  #
    # distance to right boundary
    dm[3] = (PITCH / 2 - self.y[-1]) / np.sin(self.theta_i)  #
    # distance to top boundary
    dm[4] = (-PITCH / 2 - self.x[-1]) / np.cos(self.theta_i)  #
    # distance to left boundary
    dm[5] = (-PITCH / 2 - self.y[-1]) / np.sin(self.theta_i)  #
    # distance to bottom boundary

    dm = np.round(dm, decimals=self.decimals)
    d_pos = [i for i in (dm) if i > O_SMALL]
    dmin = min(d_pos)

    if dmin > 1.001 * np.sqrt(2) * PITCH:
        raise ValueError("wrong distance")

    return dm, dmin


def update_position(self, x_old: float, y_old: float, d: float, theta_i: float) -> None:
    x_new = np.round(x_old + d * np.cos(theta_i), decimals=self.decimals)
    y_new = np.round(y_old + d * np.sin(theta_i), decimals=self.decimals)

    ########
    # boundary check
    limit = PITCH / 2 - 4 * X_STEP
    x_new = np.clip(x_new, -limit, limit)
    y_new = np.clip(y_new, -limit, limit)
    x_new = np.round(x_new, decimals=self.decimals)
    y_new = np.round(y_new, decimals=self.decimals)
    ########

    self.r_i = np.sqrt(x_new**2 + y_new**2)
    self.x.append(x_new)
    self.y.append(y_new)

    return None
