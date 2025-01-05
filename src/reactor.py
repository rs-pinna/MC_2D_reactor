import random
import math

# add folder source to path
import sys

sys.path.append("src")

import time
import numpy as np
from scipy.stats import maxwell
import pandas as pd
from src.calculation import *
from src.cross_sect import CrossSections
from src.utils import *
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
        self.Neutrons_Produced = 1
        self.Fission = 0
        self.Capture = 0
        self.Scattering = 0
        self.region = 0
        self.output_log = []
        self.decimals = int(-np.log10(X_STEP))
        self.active_pop = 1

    def main_neutron_loop(self):
        self.start_time = time.time()
        self.i = -1
        self.reactor_time = 0  # seconds
        iter_limit = 2 * self.Neutrons_Number + 30000
        while self.i < self.Neutrons_Number - 1:
            self.i += 1
            if self.i % 100 == 0:
                print(
                    f"Neutron {self.i} | {self.i/(time.time() - self.start_time + O_SMALL):.2f} n/s"
                )
            if self.i > iter_limit:
                # to avoid infinite loops
                print("Iter limit reached ", self.i)
                print("Neutrons projected ", self.Neutrons_Number)
                self.Neutrons_Number = self.i
                break

            # update of the active population by multiplication factor
            self.keff = (
                self.Neutrons_Produced + (1 - self.abs_coeff) * self.Leakage
            ) / (self.Capture + self.Fission + self.Leakage + O_SMALL)
            self.active_pop *= self.keff
            if self.active_pop <= 1 and CHAIN:
                print("Active population null")
                break

            # probability of fission and power output
            self.fission_prob = self.Fission / (
                self.Capture + self.Fission + self.Leakage * self.abs_coeff + O_SMALL
            )
            self.energy_output = self.active_pop * self.fission_prob * URAN_FISSION_E
            self.delta_t = self.reactor_time / (
                self.i + 1
            )  # avg delta t between generations
            self.power_output = self.energy_output / (self.delta_t + O_SMALL)

            # power control
            pid_control(self)

            #### Initialize neutron parameters
            self.alive = 1  # Neutron life parameter
            self.interaction = 0  # Interaction control parameter
            self.intertype = 0  # Interaction type
            self.region = 0  # Region parameter [fuel,cladding,moderator]=[0,1,2]

            #### Initialize neutron location and energy
            # Maxwellian Neutron Energy Distribution [MeV]
            self.energy_i = maxwell.rvs()
            self.speed_i = 1.383e7 * np.sqrt(self.energy_i)  # neutron speed [m/s]
            # Random number for radial locations(powerlaw distribution)
            rnd = np.random.power(2)
            # Direction of neutron over 2pi
            self.r_i = rnd * R_FUEL
            self.theta_i = 2 * np.pi * np.random.random()
            # Initial coordinates of neutron location
            self.x_i = self.r_i * np.cos(self.theta_i)
            self.y_i = self.r_i * np.sin(self.theta_i)

            ###########
            # launch neutron life simulator
            self.neutron_life()
            ###########

        self.end_time = time.time()
        output_data(self)

    def neutron_life(self):
        self.n_step = -1

        while self.alive == 1:
            # print(self.n_step)
            self.n_step += 1
            self.intertype = 0
            # evaluate macroscopic cross sections
            self.sig = CrossSections(self.energy_i, self.region)
            # maximum distance neutron goes before interaction
            self.max_d = np.round(
                np.abs((1 / self.sig[3]) * np.log(np.random.random())),
                decimals=self.decimals,
            )
            #### simulate regions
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
        # self.density = URAN_RHO  # g / cc

        # Check distance for nearest surface
        # ------------------------------------------
        df, dmin = d_fuel_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the fuel region(0)
            # and entering the cladding region(1)
            if self.verbose:
                print("fuel -> cladding")
            self.real_d = dmin + 4 * X_STEP
            self.intertype = 4
            self.region = 1
        else:
            # Neutron is interacting at fuel region
            self.real_d = self.max_d
            self.interaction = 1

        update_position(self, self.x_i, self.y_i, self.real_d, self.theta_i)

        return None

    def cladding(self):
        # =========================================================#
        # Cladding Region #
        # =========================================================#

        # Zircaloy Cladding
        self.A = ZIRC_A  # Mass Number(A) of Zirconium
        # self.density = ZIRC_RHO  # g / cc

        # Check distance for nearest surface

        dc, dmin = d_cladding_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the cladding region(1)
            self.intertype = 4
            self.real_d = dmin + 4 * X_STEP
            if dmin == dc[0] or dmin == dc[1]:
                if self.verbose:
                    print("cladding -> fuel")
                self.region = 0
            elif dmin == dc[2] or dmin == dc[3]:
                if self.verbose:
                    print("cladding -> moderator")
                self.region = 2
        else:
            self.real_d = self.max_d
            # Neutron is interacting at cladding region
            if self.verbose:
                print("interaction in cladding")
            self.interaction = 1

        update_position(self, self.x_i, self.y_i, self.real_d, self.theta_i)

        return None

    def moderator(self):

        # =========================================================#
        # Moderator Region #
        # =========================================================#
        # H2O Moderator
        self.A = WATER_A  # Mass Number(A) of H
        # self.density = WATER_RHO  # g/cc

        dm, dmin = d_moderator_surfaces(self)

        if self.max_d >= dmin:
            # Neutron is leaving the moderator region(2)
            self.real_d = dmin
            self.intertype = 4
            update_position(self, self.x_i, self.y_i, self.real_d, self.theta_i)

            if dmin == dm[0] or dmin == dm[1]:
                if self.verbose:
                    print("moderator -> cladding")
                self.region = 1
            elif dmin == dm[2] or dmin == dm[4]:
                if self.verbose:
                    print("leaving from left/right boundary")
                periodic_boundary(self, on="x")

            elif dmin == dm[3] or dmin == dm[5]:
                if self.verbose:
                    print("leaving from top/bottom boundary")
                periodic_boundary(self, on="y")
        else:
            self.real_d = self.max_d
            if self.verbose:
                print("interaction in moderator")
            self.interaction = 1
            update_position(self, self.x_i, self.y_i, self.real_d, self.theta_i)

        return None

    def interact(self):
        self.real_d = 0  # neutron interact on the same spot
        self.interaction = 0
        rnd = np.random.random()
        self.reactor_time += O_SMALL

        if rnd <= (self.sig[0] / self.sig[3]):
            fission(self)
        elif (self.sig[0] / self.sig[3]) < rnd and (
            rnd <= (self.sig[0] + self.sig[1]) / self.sig[3]
        ):
            capture(self)
        else:
            inelastic_scattering(self)
        #
        if self.log_data:
            neutron_log(self)

        return None
