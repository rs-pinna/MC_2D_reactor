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

from src.calc_utils import CalcGroup
from src.cross_sect import CrossSections
from src.constants import *

np.random.seed()


def d_nearest_surface(self, x, y, theta, r_bound):
    a = 1
    b = 2 * (x[-1] * np.cos(theta) + y[-1] * np.sin(theta))
    c = x[-1] ** 2 + y[-1] ** 2 - r_bound**2
    delta = b**2 - 4 * a * c
    
    if delta < 0:
        print("delta cannot be negative")
        break

    sqrt_delta = delta**0.5
    df = [(-b - sqrt_delta) / (2 * a), (-b + sqrt_delta) / (2 * a)]

    d_pos = [d for d in df if d > O_SMALL]
    if not d_pos:
        print("No valid positive distances")
        break

    return min(d_pos)
    
    
def d_cladding_surfaces(x, y, theta):
    """
    Calculate the distances to the inner and outer cladding surfaces
    from a point (x, y) with direction angle theta.
    """
    a = 1
    b = 2 * (x * np.cos(theta) + y * np.sin(theta))
    c_in = x**2 + y**2 - R_CLAD_IN**2
    c_out = x**2 + y**2 - R_CLAD_OUT**2

    delta_in = b**2 - 4 * a * c_in
    delta_out = b**2 - 4 * a * c_out

    if delta_in >= 0:
        d_in = (-b - delta_in**0.5) / (2 * a)
    else:
        d_in = O_BIG

    if delta_out >= 0:
        d_out = (-b - delta_out**0.5) / (2 * a)
    else:
        d_out = O_BIG
    dc = [d for d in (d_in, d_out) if d > O_SMALL]
    
    return min(dc)

class Reactor():
    
    def __init__(self, Neutrons_Number: int, x : float, y : float, theta : float, sig :list) -> None:
        self.Neutrons_Number = Neutrons_Number
        self.x = x
        self.y = y
        self.theta = theta
        self.sig = sig
        self.FuelSurfNeuNum = 0
        self.Energy = 0
        self.CladSurfNeuNum = 0
        self.abs_coeff = 0
        self.alive = 1
        self.Leakage = 0
        self.A
        self.density
        self.interaction_point_x = []
        self.interaction_point_y = []
        self.Neutrons_Produced = 0
        self.Fission = 0
        self.Capture = 0
        self.Scattering = 0
        

    def fuel(self):
        # =========================================================#
        # Fuel Region #
        # =========================================================#

        self.A = URAN_A  # Mass Number(A) of Uranium
        self.density = URAN_RHO  # g / cc
        if regionchange == 0:
            self.theta = 2 * np.pi * np.random.random()  # sample new direction angle

        d = -(1 / self.sig[3]) * np.log(
            np.random.random()
        )  # the distance neutron goes before interaction

        # Check distance for nearest surface
        # ------------------------------------------
        dmin = self.d_nearest_surface(self.x, self.y, self.theta, R_FUEL)


        if d >= dmin:
            # Neutron is leaving the fuel region(0)
            # and entering the cladding region(1)

            # print("fuel -> cladding")
            self.FuelSurfNeuNum[CalcGroup(self.Energy)] += 1                )
            regionchange = 1
            surface = 1
            region = 1
            _d = dmin
        else:
            # Neutron is interacting at fuel region
            # print("interaction in fuel")
            interaction = 1
            _d = d

        self.x.append(
            self.x[-1] + _d * np.cos(self.theta)
        )  # x coordinate of projected interaction point
        self.y.append(
            self.y[-1] + _d * np.sin(self.theta)
        )  # y coordinate of projected interaction point

        return None

    def cladding(self):
        # =========================================================#
        # Cladding Region #
        # =========================================================#
        # Zircaloy Cladding
        self.A = ZIRC_A  # Mass Number(A) of Zirconium
        self.density = ZIRC_RHO  # g / cc
        # print("cladding(Zirconium)")
        if regionchange == 0:
            # print("new theta")
            theta = 2 * np.pi * np.random.random()  # sample new direction angle
        
        d = -(1 / self.sig[3]) * np.log(
            np.random.random()
        )  # the distance neutron goes before interaction
        # print(d,theta)
        # Check distance for nearest surface

        dmin = d_cladding_surfaces(self.x[-1], self.y[-1], theta)
        
        if d >= dmin:
            # Neutron is leaving the cladding region(1)
            self.CladSurfNeuNum[CalcGroup(self.Energy)] += 1
            regionchange = 1
            if dmin == dc1 or dmin == dc2:
                # print("cladding -> fuel")
                region = 0
                surface = 1
            elif dmin == dc3 or dmin == dc4:
                # print("cladding -> moderator")
                region = 2
                surface = 1
            _d = dmin
        else:
            # Neutron is interacting at cladding region
            # print("interaction in cladding")
            interaction = 1
            _d = d
            
        self.x.append(self.x[-1] + _d * np.cos(theta))  # x
        # coordinate of projected interaction point
        self.y.append(self.y[-1] + _d * np.sin(theta))  # y
        # coordinate of projected interaction point

    def moderator(self):
        # =========================================================#
        # Moderator Region #
        # =========================================================#
        # H2O Moderator
        self.A = WATER_A  # Mass Number(A) of H
        self.density = WATER_RHO  # g/cc
        # print("moderator(water)")
        if regionchange == 0:
            # print("new theta")
            theta = 2 * np.pi * np.random.random()  #
            # sample new direction angle
            
        d = -(1 / self.sig[3]) * np.log(np.random.random())  #
        # the distance neutron goes before interaction
        # print(d, theta)
        # Check distance for nearest surface
        # ------------------------------------------
        # --
        a = 1
        b = 2 * (self.x[-1] * np.cos(theta) + self.y[-1] * np.sin(theta))
        c_out = self.x[-1] ** 2 + self.y[-1] ** 2 - R_CLAD_OUT**2
        delta_out = b**2 - 4 * a * c_out
        dm = []
        d_pos = []
        if delta_out >= 0:
            dm1 = (-b - delta_out**0.5) / (2 * a)
            dm.append(dm1)
            dm2 = (-b + delta_out**0.5) / (2 * a)
            dm.append(dm2)
            dm3 = (PITCH / 2 - self.x[-1]) / np.cos(self.theta)  #
            # distance to right boundary
            dm.append(dm3)
            dm4 = (PITCH / 2 - self.y[-1]) / np.sin(self.theta)  #
            # distance to top boundary
            dm.append(dm4)
            dm5 = (-PITCH / 2 - self.x[-1]) / np.cos(self.theta)  #
            # distance to left boundary
            dm.append(dm5)
            dm6 = (-PITCH / 2 - self.y[-1]) / np.sin(self.theta)  #
            # distance to bottom boundary
            dm.append(dm6)
        else:
            # print("no intersection with cladding
            # outer surface")
            dm1 = O_BIG
            dm2 = O_BIG
            dm3 = (PITCH / 2 - self.x[-1]) / np.cos(self.theta)  #
            # distance to right boundary
            dm.append(dm3)
            dm4 = (PITCH / 2 - self.y[-1]) / np.sin(self.theta)  #
            # distance to top boundary
            dm.append(dm4)
            dm5 = (-PITCH / 2 - self.x[-1]) / np.cos(self.theta)  #
            # distance to left boundary
            dm.append(dm5)
            dm6 = (-PITCH / 2 - y[-1]) / np.sin(self.theta)  #
            # distance to bottom boundary
            dm.append(dm6)
        
        d_pos = [i for i in dm if i > O_SMALL]
        dmin = min(d_pos)

        if d >= dmin:
            # Neutron is leaving the moderator region(2)
            regionchange = 1
            self.x.append(self.x[-1] + dmin * np.cos(theta))
            self.y.append(self.y[-1] + dmin * np.sin(theta))

            if dmin == dm1 or dmin == dm2:
                # print("moderator -> cladding")
                region = 1
            elif dmin == dm3 or dmin == dm5:
                # print("leaving from right boundary")
                self.alive = np.random.choice([0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)])
                boundary = 1
                self.Leakage += 1
                # print("appeared from left boundary")
                self.x.append(-self.x[-1])
                self.y.append(self.y[-1])
            elif dmin == dm4 or dmin == dm6:
                # print("leaving from top/bottom boundary")
                self.alive = np.random.choice([0, 1], p=[self.abs_coeff, (1 - self.abs_coeff)])
                boundary = 1
                self.Leakage += 1
                # print("appeared at opposite boundary")
                self.x.append(self.x[-1])
                self.y.append(-self.y[-1])
                
        else:
            # Neutron is interacting at moderator region
            # print("interaction in cladding")
            interaction = 1
            self.x.append(self.x[-1] + d * np.cos(self.theta))  # x
            # coordinate of projected interaction point
            self.y.append(self.y[-1] + d * np.sin(self.theta))  # y
            # coordinate of projected interaction point


    def interact(self):
        interaction = 0
        self.interaction_point_x.append(x[-1])
        self.interaction_point_y.append(y[-1])
        # Find interaction type with MC
        rnd = np.random.random()
        if rnd <= (self.sig[0] / self.sig[3]):
            # print("Fission")
            _color = "r"
            self.Fission += 1
            self.alive = 0
            nf = np.random.choice([2, 3])
            self.Neutrons_Produced += nf

            ######### chain reaction  ########
            if self.chain:
                self.Neutrons_Number += nf
                theta1 = np.append(theta1, theta1[i] * np.ones(nf))
                r = np.append(r, r[i] * np.ones(nf))
                Neutrons_Energy = np.append(
                    Neutrons_Energy, maxwell.rvs(size=nf)
                )
            ###################################

        elif (self.sig[0] / self.sig[3]) < rnd and rnd <= ((self.sig[0] + self.sig[1]) / self.sig[3]):
            # print("Capture")
            _color = "b"
            self.Capture += 1
            alive = 0
        else:
            # print("Scattering")
            _color = "y"
            self.Scattering += 1
            alive = 1
            # =====================
            # Neutron Slowing Down
            # =====================
            ksi = 1 + np.log((self.A - 1) / (self.A + 1)) * (self.A - 1) ** 2 / (
                2 * self.A
            )  # Collision Energy Loss Parameter
            self.E.append(
                self.E[-1] * np.exp(-ksi)
            )  # Average Energy of Neutron after collision
            Energy = self.E[-1]