import random
import math

# add folder source to path
import sys

sys.path.append("src")

import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import maxwell
from scipy.interpolate import interp1d
import pandas as pd
from src.calculation import CalcGroup, d_nearest_surface, d_cladding_surfaces
from src.cross_sect import CrossSections
from src.utils import output
from src.constants import *

np.random.seed()


class Reactor:

    def __init__(self, Neutrons_Number: int) -> None:
        self.Neutrons_Number = Neutrons_Number
        self.chain = False
        self.abs_coeff = 0.04
        self.FuelSurfNeuNum = 0
        self.CladSurfNeuNum = 0
        self.alive = 1
        self.Leakage = 0
        self.interaction_point_x = []
        self.interaction_point_y = []
        self.FuelSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        self.CladSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
        self.Neutrons_Produced = 0
        self.Fission = 0
        self.nu = 0
        self.Capture = 0
        self.Scattering = 0
        self.region = 0
        self.output_log = pd.DataFrame()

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

    def output(self):
        self.output_log = pd.concat(
            [
                self.output_log,
                pd.DataFrame(
                    [
                        {
                            "neutron": self.i,
                            "step": self.n_step,
                            "energy": self.Energy,
                            "speed": self.speed_i,
                            "x": self.x[-1],
                            "y": self.y[-1],
                            "theta": self.theta_i,
                            "region": self.region,
                            "interaction": self.interaction,
                            "interact_type": self.intertype,
                        }
                    ]
                ),
            ],
            ignore_index=True,
        )
        return None

    def main_neutron_loop(self):
        self.start_time = time.time()
        self.i = -1
        iter_limit = 2 * self.Neutrons_Number + 30000
        while self.i < self.Neutrons_Number - 1:
            self.i += 1
            # for i in range(Neutrons_Number):  # Loop for each neutron
            if self.i % 100 == 0:
                print("Neutron ", self.i)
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
            self.x = []  # list for x coordinate of neutron location
            self.y = []  # list for y coordinate of neutron location
            self.x.append(
                self.r_i * np.cos(self.theta_i)
            )  # Initial x coordinate of radial neutron location
            self.y.append(
                self.r_i * np.sin(self.theta_i)
            )  # Initial y coordinate of radial neutron location

            self.neutron_life()   # launch neutron life simulator
            ################

        self.end_time = time.time()
        output(self)

    def neutron_life(self):
        self.n_step = -1
        
        while self.alive == 1:
            self.n_step += 1
            # TODO: calculate passing time
            self.speed_i = 1.383e4 * np.sqrt(
                self.Energy * 1e6
            )  # current neutron speed [m/s]
            # evaluate macroscopic cross sections
            self.sig = CrossSections(self.Energy, self.region)
            self.output()
            self.fuel()
            self.cladding()
            self.moderator()
            self.interact()
        else:
            self.n_step += 1
            self.output()

    def fuel(self):
        # =========================================================#
        # Fuel Region #
        # =========================================================#
        if self.region != 0:
            return None

        self.A = URAN_A  # Mass Number(A) of Uranium
        self.density = URAN_RHO  # g / cc
        if self.regionchange == 0:
            self.theta_i = 2 * np.pi * np.random.random()  # sample new direction angle

        self.d = -(1 / self.sig[3]) * np.log(
            np.random.random()
        )  # the distance neutron goes before interaction

        # Check distance for nearest surface
        # ------------------------------------------
        dmin = d_nearest_surface(self)

        if self.d >= dmin:
            # Neutron is leaving the fuel region(0)
            # and entering the cladding region(1)

            # print("fuel -> cladding")
            self.FuelSurfNeuNum[CalcGroup(self.Energy)] += 1
            self.regionchange = 1
            self.surface = 1
            self.region = 1
            _d = dmin
        else:
            # Neutron is interacting at fuel region
            # print("interaction in fuel")
            self.interaction = 1
            _d = self.d

        self.x.append(
            self.x[-1] + _d * np.cos(self.theta_i)
        )  # x coordinate of projected interaction point
        self.y.append(
            self.y[-1] + _d * np.sin(self.theta_i)
        )  # y coordinate of projected interaction point

        return None

    def cladding(self):
        # =========================================================#
        # Cladding Region #
        # =========================================================#
        if self.region != 1:
            return None

        # Zircaloy Cladding
        self.A = ZIRC_A  # Mass Number(A) of Zirconium
        self.density = ZIRC_RHO  # g / cc
        # print("cladding(Zirconium)")
        if self.regionchange == 0:
            # print("new theta")
            self.theta_i = 2 * np.pi * np.random.random()  # sample new direction angle

        self.d = -(1 / self.sig[3]) * np.log(
            np.random.random()
        )  # the distance neutron goes before interaction
        # print(d,theta)
        # Check distance for nearest surface

        dmin = d_cladding_surfaces(self)

        if self.d >= dmin:
            # Neutron is leaving the cladding region(1)
            self.CladSurfNeuNum[CalcGroup(self.Energy)] += 1
            self.regionchange = 1
            if dmin == self.dc1 or dmin == self.dc2:
                # print("cladding -> fuel")
                self.region = 0
                self.surface = 1
            elif dmin == self.dc3 or dmin == self.dc4:
                # print("cladding -> moderator")
                self.region = 2
                self.surface = 1
            _d = dmin
        else:
            # Neutron is interacting at cladding region
            # print("interaction in cladding")
            self.interaction = 1
            _d = self.d

        self.x.append(self.x[-1] + _d * np.cos(self.theta_i))  # x
        # coordinate of projected interaction point
        self.y.append(self.y[-1] + _d * np.sin(self.theta_i))  # y
        # coordinate of projected interaction point

    def moderator(self):
        if self.region != 2:
            return None

        # =========================================================#
        # Moderator Region #
        # =========================================================#
        # H2O Moderator
        self.A = WATER_A  # Mass Number(A) of H
        self.density = WATER_RHO  # g/cc
        # print("moderator(water)")
        if self.regionchange == 0:
            # print("new theta")
            self.theta_i = 2 * np.pi * np.random.random()  #
            # sample new direction angle

        self.d = -(1 / self.sig[3]) * np.log(np.random.random())  #
        # the distance neutron goes before interaction
        # print(d, theta)
        # Check distance for nearest surface
        # ------------------------------------------
        # --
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
            dm2 = O_BIG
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

        d_pos = [i for i in dm if i > O_SMALL]
        dmin = min(d_pos)

        if self.d >= dmin:
            # Neutron is leaving the moderator region(2)
            self.regionchange = 1
            self.x.append(self.x[-1] + dmin * np.cos(self.theta_i))
            self.y.append(self.y[-1] + dmin * np.sin(self.theta_i))

            if dmin == dm1 or dmin == dm2:
                # print("moderator -> cladding")
                self.region = 1
            elif dmin == dm3 or dmin == dm5:
                # print("leaving from right boundary")
                self.alive = np.random.choice(
                    [0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)]
                )
                self.boundary = 1
                self.Leakage += 1
                # print("appeared from left boundary")
                self.x.append(-self.x[-1])
                self.y.append(self.y[-1])
            elif dmin == dm4 or dmin == dm6:
                # print("leaving from top/bottom boundary")
                self.alive = np.random.choice(
                    [0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)]
                )
                self.boundary = 1
                self.Leakage += 1
                # print("appeared at opposite boundary")
                self.x.append(self.x[-1])
                self.y.append(-self.y[-1])

        else:
            # Neutron is interacting at moderator region
            # print("interaction in cladding")
            self.interaction = 1
            self.x.append(self.x[-1] + self.d * np.cos(self.theta_i))  # x
            # coordinate of projected interaction point
            self.y.append(self.y[-1] + self.d * np.sin(self.theta_i))  # y
            # coordinate of projected interaction point

    def interact(self):
        if self.interaction != 1:
            return None
        self.interaction_point_x.append(self.x[-1])
        self.interaction_point_y.append(self.y[-1])
        # Find interaction type with MC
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
                self.theta1 = np.append(self.theta1, self.theta_i * np.ones(self.nf))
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
            self.E.append(
                self.E[-1] * np.exp(-self.ksi)
            )  # Average Energy of Neutron after collision
            self.Energy = self.E[-1]
