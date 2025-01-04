import random
import math

# add folder source to path
import sys

sys.path.append("src")

import time
import numpy as np
from scipy.stats import maxwell
import pandas as pd
from src.calculation import (
    d_fuel_surfaces,
    d_cladding_surfaces,
    d_moderator_surfaces,
    update_position,
)
from src.cross_sect import CrossSections
from src.utils import output_print, neutron_log, plotting
from src.constants import *

np.random.seed()


class Reactor:

    def __init__(self, Neutrons_Number: int) -> None:
        self.Neutrons_Number = Neutrons_Number
        self.chain = CHAIN
        self.abs_coeff = ABS_COEFF
        self.verbose = VERBOSE
        self.log_data = LOG_DATA
        self.alive = 1
        self.Leakage = 0
        self.max_d = 0
        self.real_d = 0
        self.Neutrons_Produced = 0
        self.Fission = 0
        self.nu = 0
        self.Capture = 0
        self.Scattering = 0
        self.region = 0
        self.output_log = pd.DataFrame()
        self.decimals = int(-np.log10(X_STEP))

        # =========================================================#
        # Spatial and Energy Distribution of Neutrons #
        # =========================================================#
        self.Neutrons_Energy = maxwell.rvs(
            size=self.Neutrons_Number
        )  # Maxwellian Neutron Energy Distribution [MeV]
        self.theta1 = (
            2 * np.pi * np.random.random((self.Neutrons_Number))
        )  # Angular location of initial neutron over 2pi
        rnd = np.random.power(
            2, size=(self.Neutrons_Number)
        )  # Random number for radial locations(powerlaw distribution)
        self.r1 = rnd * R_FUEL  # Radial locations of initial neutrons over r

    def main_neutron_loop(self):
        self.start_time = time.time()
        self.i = -1
        self.reactor_time = 0  # seconds
        iter_limit = 2 * self.Neutrons_Number + 30000
        while self.i < self.Neutrons_Number - 1:
            self.i += 1
            # for i in range(Neutrons_Number):  # Loop for each neutron
            if self.i % 100 == 0:
                print(
                    f"Neutron {self.i} | {self.i/(time.time() - self.start_time + O_SMALL):.2f} n/s"
                )
            if self.i > iter_limit:
                print("Iter limit reached ", self.i)
                print("Neutrons projected ", Neutrons_Number)
                Neutrons_Number = self.i
                break

            # Initialize parameters
            self.alive = 1  # Neutron life parameter
            self.interaction = 0  # Interaction control parameter
            self.intertype = 0  # Interaction type
            self.boundary = 0  # Boundary control parameter
            self.regionchange = 0  # Region change control parameter
            self.surface = 0  # Surface control parameter
            self.region = (
                0  # Region control parameter, [fuel,cladding,moderator]=[0,1,2]
            )

            # Initialize neutron location and energy
            self.E = []  # list for neutron energy
            self.E.append(self.Neutrons_Energy[self.i])
            self.Energy = self.E[-1]
            self.r_i = self.r1[self.i]
            self.theta_i = self.theta1[self.i]

            # TODO: eliminare array statici di x, y, e theta
            self.x = []  # list for x coordinate of neutron location
            self.y = []  # list for y coordinate of neutron location
            self.x.append(
                self.r_i * np.cos(self.theta_i)
            )  # Initial x coordinate of radial neutron location
            self.y.append(
                self.r_i * np.sin(self.theta_i)
            )  # Initial y coordinate of radial neutron location

            self.neutron_life()  # launch neutron life simulator

            if self.log_data:
                neutron_log(self)
            ################

        self.end_time = time.time()
        output_print(self)
        if self.log_data:
            self.output_log.to_csv("output_log.csv", float_format="%.5f", index=False)
            plotting(self)

    def neutron_life(self):
        self.n_step = -1

        while self.alive == 1:
            # print(self.n_step)
            self.n_step += 1
            self.speed_i = 1.383e7 * np.sqrt(self.Energy)  # current neutron speed [m/s]
            # TODO: calculate passing time in reactor
            delta_t = self.real_d / self.speed_i
            self.reactor_time += delta_t
            if self.log_data:
                neutron_log(self)
            self.intertype = 0
            # evaluate macroscopic cross sections
            self.sig = CrossSections(self.Energy, self.region)
            # the maximum distance neutron goes before interaction
            self.max_d = np.round(
                np.abs((1 / self.sig[3]) * np.log(np.random.random())),
                decimals=self.decimals,
            )

            # simulate regions
            if self.interaction == 1:
                self.interact()
                continue
            if self.region == 0:
                self.fuel()
                continue
            if self.region == 1:
                self.cladding()
                continue
            if self.region == 2:
                self.moderator()
                continue

    def fuel(self):
        # =========================================================#
        # Fuel Region #
        # =========================================================#

        self.A = URAN_A  # Mass Number(A) of Uranium
        self.density = URAN_RHO  # g / cc

        # Check distance for nearest surface
        # ------------------------------------------
        df, dmin = d_fuel_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the fuel region(0)
            # and entering the cladding region(1)
            if self.verbose:
                print("fuel -> cladding")
            self.real_d = dmin + 4 * X_STEP
            self.regionchange = 1
            self.surface = 1
            self.region = 1
        else:
            # Neutron is interacting at fuel region
            # print("interaction in fuel")
            self.real_d = self.max_d
            self.interaction = 1

        update_position(self, self.x[-1], self.y[-1], self.real_d, self.theta_i)

        return None

    def cladding(self):
        # =========================================================#
        # Cladding Region #
        # =========================================================#

        # Zircaloy Cladding
        self.A = ZIRC_A  # Mass Number(A) of Zirconium
        self.density = ZIRC_RHO  # g / cc

        # Check distance for nearest surface

        dc, dmin = d_cladding_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the cladding region(1)
            self.regionchange = 1
            self.real_d = dmin + 4 * X_STEP
            if dmin == dc[0] or dmin == dc[1]:
                if self.verbose:
                    print("cladding -> fuel")
                self.region = 0
                self.surface = 1
            elif dmin == dc[2] or dmin == dc[3]:
                if self.verbose:
                    print("cladding -> moderator")
                self.region = 2
                self.surface = 1
        else:
            self.real_d = self.max_d
            # Neutron is interacting at cladding region
            if self.verbose:
                print("interaction in cladding")
            self.interaction = 1

        update_position(self, self.x[-1], self.y[-1], self.real_d, self.theta_i)

        return None

    def moderator(self):

        # =========================================================#
        # Moderator Region #
        # =========================================================#
        # H2O Moderator
        self.A = WATER_A  # Mass Number(A) of H
        self.density = WATER_RHO  # g/cc

        dm, dmin = d_moderator_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the moderator region(2)
            self.real_d = dmin
            self.regionchange = 1
            update_position(self, self.x[-1], self.y[-1], self.real_d, self.theta_i)
            if self.log_data:
                neutron_log(self)

            if dmin == dm[0] or dmin == dm[1]:
                if self.verbose:
                    print("moderator -> cladding")
                self.region = 1
                update_position(self, self.x[-1], self.y[-1], 4 * X_STEP, self.theta_i)
            elif dmin == dm[2] or dmin == dm[4]:
                if self.verbose:
                    print("leaving from left/right boundary")
                self.alive = np.random.choice(
                    [0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)]
                )
                self.boundary = 1
                self.Leakage += 1
                # print("appeared from opposite boundary")
                self.x.append(-self.x[-1] * (1 - 4 * X_STEP))
                self.y.append(self.y[-1])
            elif dmin == dm[3] or dmin == dm[5]:
                if self.verbose:
                    print("leaving from top/bottom boundary")
                self.alive = np.random.choice(
                    [0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)]
                )
                self.boundary = 1
                self.Leakage += 1
                # print("appeared at opposite boundary")
                self.x.append(self.x[-1])
                self.y.append(-self.y[-1] * (1 - 4 * X_STEP))
        else:
            self.real_d = self.max_d
            if self.verbose:
                print("interaction in moderator")
            self.interaction = 1
            update_position(self, self.x[-1], self.y[-1], self.real_d, self.theta_i)

        return None

    def interact(self):
        self.real_d = 0  # neutron interact on the same spot
        self.interaction = 0
        rnd = np.random.random()
        if rnd <= (self.sig[0] / self.sig[3]):
            self.intertype = 1  # fission
            self._color = "r"
            self.Fission += 1
            self.alive = 0
            self.nf = np.random.choice([2, 3])
            self.Neutrons_Produced += self.nf
            ######### chain reaction  ########
            if self.chain:
                self.Neutrons_Number += self.nf
                self.theta1 = np.append(
                    self.theta1, 2 * np.pi * np.random.random((self.nf))
                )
                self.r1 = np.append(self.r1, self.r_i * np.ones(self.nf))
                self.Neutrons_Energy = np.append(
                    self.Neutrons_Energy, maxwell.rvs(size=self.nf)
                )
            ###################################

        elif (self.sig[0] / self.sig[3]) < rnd and rnd <= (
            (self.sig[0] + self.sig[1]) / self.sig[3]
        ):
            self.intertype = 2  # capture
            self._color = "b"
            self.Capture += 1
            self.alive = 0
        else:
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
                THERMAL_E, self.E[-1] * np.exp(-self.ksi)
            )  # new energy until thermalization
            self.E.append(new_E)  # Average Energy of Neutron after collision
            self.Energy = self.E[-1]
            self.theta_i = 2 * np.pi * np.random.random()  # new direction

        return None
