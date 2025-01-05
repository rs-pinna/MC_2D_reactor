import sys

sys.path.append("src")
from src.constants import *
from src.utils import neutron_log


def d_fuel_surfaces(self):

    #############
    # Grazing control
    r_i = np.sqrt(self.x_i**2 + self.y_i**2)
    if np.abs(R_FUEL - r_i) < 8 * X_STEP:
        if self.verbose:
            print("Grazing impact on fuel")
        # Ensure that the neutron is inside the region
        self.x_i -= 8 * X_STEP * np.sign(self.x_i)
        self.y_i -= 8 * X_STEP * np.sign(self.y_i)
        self.x_i = np.round(self.x_i, decimals=self.decimals)
        self.y_i = np.round(self.y_i, decimals=self.decimals)
    #############

    a = 1
    b = 2 * (self.x_i * np.cos(self.theta_i) + self.y_i * np.sin(self.theta_i))
    c = self.x_i**2 + self.y_i**2 - R_FUEL**2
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
    r_i = np.sqrt(self.x_i**2 + self.y_i**2)
    if np.abs(r_i - R_CLAD_OUT) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on outer cladding")
        # Ensure that the neutron is inside the region
        self.x_i -= 4 * X_STEP * np.sign(self.x_i)
        self.y_i -= 4 * X_STEP * np.sign(self.y_i)
        self.x_i = np.round(self.x_i, decimals=self.decimals)
        self.y_i = np.round(self.y_i, decimals=self.decimals)
    elif np.abs(r_i - R_CLAD_IN) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on inner cladding")
        # Ensure that the neutron is inside the region
        self.x_i += 2 * X_STEP * np.sign(self.x_i)
        self.y_i += 2 * X_STEP * np.sign(self.y_i)
        self.x_i = np.round(self.x_i, decimals=self.decimals)
        self.y_i = np.round(self.y_i, decimals=self.decimals)
    ###########
    a = 1
    b = 2 * (self.x_i * np.cos(self.theta_i) + self.y_i * np.sin(self.theta_i))
    c_in = self.x_i**2 + self.y_i**2 - R_CLAD_IN**2
    c_out = self.x_i**2 + self.y_i**2 - R_CLAD_OUT**2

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
    r_i = np.sqrt(self.x_i**2 + self.y_i**2)
    if np.abs(r_i - R_CLAD_OUT) < 4 * X_STEP:
        if self.verbose:
            print("Grazing impact on moderator")
        self.x_i += 4 * X_STEP * np.sign(self.x_i)
        self.y_i += 4 * X_STEP * np.sign(self.y_i)
        self.x_i = np.round(self.x_i, decimals=self.decimals)
        self.y_i = np.round(self.y_i, decimals=self.decimals)
    #
    #########

    a = 1
    b = 2 * (self.x_i * np.cos(self.theta_i) + self.y_i * np.sin(self.theta_i))
    c_out = self.x_i**2 + self.y_i**2 - R_CLAD_OUT**2
    delta_out = b**2 - 4 * a * c_out
    dm = [0] * 6
    d_pos = []
    if delta_out >= 0:
        dm[0] = (-b - delta_out**0.5) / (2 * a)
        dm[1] = (-b + delta_out**0.5) / (2 * a)
    else:
        dm[0] = O_BIG
        dm[1] = O_BIG

    dm[2] = (PITCH / 2 - self.x_i) / np.cos(self.theta_i)  #
    # distance to right boundary
    dm[3] = (PITCH / 2 - self.y_i) / np.sin(self.theta_i)  #
    # distance to top boundary
    dm[4] = (-PITCH / 2 - self.x_i) / np.cos(self.theta_i)  #
    # distance to left boundary
    dm[5] = (-PITCH / 2 - self.y_i) / np.sin(self.theta_i)  #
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
    ########

    ### update position and time
    self.reactor_time += d / self.speed_i
    self.r_i = np.sqrt(x_new**2 + y_new**2)
    self.x_i = np.round(x_new, decimals=self.decimals)
    self.y_i = np.round(y_new, decimals=self.decimals)
    if self.log_data:
        neutron_log(self)

    return None


def periodic_boundary(self, on: str):
    # print("appeared from opposite boundary")
    self.alive = np.random.choice([0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)])
    self.Leakage += 1

    ### update position and time
    self.reactor_time += 4 * X_STEP / self.speed_i
    if on == "x":
        self.x_i = np.round(-self.x_i * (1 - 4 * X_STEP), decimals=self.decimals)
    elif on == "y":
        self.y_i = np.round(-self.y_i * (1 - 4 * X_STEP), decimals=self.decimals)
    else:
        raise NotImplementedError("Dimension not implemented")

    if self.log_data:
        neutron_log(self)


def fission(self):
    self.intertype = 1  # fission
    self._color = "r"
    self.Fission += 1
    self.alive = 0
    self.nf = np.random.choice([2, 3])
    self.Neutrons_Produced += self.nf
    ######### chain reaction  ########
    if self.chain:
        self.Neutrons_Number += self.nf
    ###################################


def capture(self):
    self.intertype = 2  # capture
    self._color = "b"
    self.Capture += 1
    self.alive = 0


def inelastic_scattering(self):
    self.intertype = 3  # scatter
    self._color = "y"
    self.Scattering += 1
    self.alive = 1
    # =====================
    # Neutron Slowing Down
    # =====================
    self.ksi = 1 + np.log((self.A - 1) / (self.A + 1)) * (self.A - 1) ** 2 / (
        2 * self.A
    )  # Collision Energy Loss Parameter
    new_E = max(
        THERMAL_E, self.energy_i * np.exp(-self.ksi)
    )  # new energy until thermalization
    self.energy_i = new_E
    self.theta_i += (
        np.pi * (1 - np.exp(-self.ksi)) * np.random.choice([-1, 1])
    )  # new direction
    self.speed_i = 1.383e7 * np.sqrt(self.energy_i)  # current neutron speed [m/s]


def pid_control(self) -> None:
    # if self.power_output > 1.1 * TARGET_PWR:
    #    self.abs_coeff *= 1.05
    # elif self.power_output < 0.9 * TARGET_PWR:
    #    self.abs_coeff *= 0.95

    prop_k = PROP_K
    int_k = INT_K

    error = self.power_output / TARGET_PWR - 1
    p = 1 + prop_k * error
    i = int_k * error
    self.abs_coeff *= p
    self.abs_coeff += i

    self.abs_coeff = np.clip(self.abs_coeff, 0, 1)
