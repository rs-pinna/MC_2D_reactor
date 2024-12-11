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

"""
Qualifying Monte Carlo program for neutron transport calculations.

Parameters
----------
Neutrons_Number : int
    Number of neutrons to simulate.

Notes
-----
The program simulates the transport of neutrons in a 2D lattice of
fuel rods and cladding. It uses a Monte Carlo method to track the
interactions of the neutrons with the material and calculate the
effective multiplication factor.

Returns
-------
None
"""


def MC_2D_reactor(Neutrons_Number: int) -> None:

    # =========================================================#
    # Initialization #
    # =========================================================#
    abs_wall = True  # absorbing boundary
    chain = False  # chain reaction

    Neutrons_Produced = 0  # Number of fission neutrons
    interaction_point_x = []  # list for x coordinate of interaction point
    interaction_point_y = []  # list for y coordinate of interaction point
    FuelSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    CladSurfNeuNum = 10 * [0]  # [0, 0, 0, 0, 0, 0, 0, 0, 0, 0]

    Fission = 0  # Number of fission interactions
    nu = 0
    Capture = 0  # Number of absorption interactions
    Scattering = 0  # Number of scattering interactions
    Leakage = 0  # Number of leaked neutrons

    # =========================================================#
    # Spatial and Energy Distribution of Neutrons #
    # =========================================================#
    Neutrons_Energy = maxwell.rvs(
        size=Neutrons_Number
    )  # Maxwellian Neutron Energy Distribution [MeV]
    theta1 = (
        2 * np.pi * np.random.random((Neutrons_Number))
    )  # Angular location of initial neutron over 2pi
    rnd = np.random.power(
        2, size=(Neutrons_Number)
    )  # Random number for radial locations(powerlaw distribution)
    r = rnd * R_FUEL  # Radial locations of initial neutrons over r

    plt.figure(figsize=(10, 10))
    # =========================================================#
    # Calculations #
    # =========================================================#

    # save the time at this point
    start_time = time.time()
    i = -1
    iter_limit = 3 * Neutrons_Number
    while i < Neutrons_Number - 1:
        i += 1
        # for i in range(Neutrons_Number):  # Loop for each neutron
        if i % 1000 == 0:
            print("Neutron ", i)
        if i > iter_limit:
            break

        # Initialize parameters
        alive = 1  # Neutron life parameter
        interaction = 0  # Interaction control parameter
        boundary = 0  # Boundary control parameter
        regionchange = 0  # Region change control parameter
        surface = 0  # Surface control parameter
        region = 0  # Region control parameter, [fuel,cladding,moderator]=[0,1,2]

        # Initilize neutron location and energy
        E = []  # list for neutron energy
        E.append(Neutrons_Energy[i])
        Energy = E[-1]
        x = []  # list for x coordinate of neutron location
        y = []  # list for y coordinate of neutron location
        x.append(
            r[i] * np.cos(theta1[i])
        )  # Initial x coordinate of radial neutron location
        y.append(
            r[i] * np.sin(theta1[i])
        )  # Initial y coordinate of radial neutron location
        plt.plot(x, y, "*g")  # Mark initial position of neutron

        # Track neutron while it is alive
        while alive == 1:

            # evaluate macroscopic cross sections
            sig = CrossSections(
                Energy, region
            )  # Load Cross Sections sig=[sig_f,sig_c,sig_s,sig_t]

            # =========================================================#
            # Fuel Region #
            # =========================================================#
            if region == 0:
                # print("fuel(UO2)")
                # UO2 Fuel

                A = URAN_A  # Mass Number(A) of Uranium
                density = URAN_RHO  # g / cc
                if regionchange == 0:
                    # print("new theta")
                    theta = 2 * np.pi * np.random.random()  # sample new direction angle
                else:
                    # print("same theta")
                    theta = theta  # keep direction angle same
                    regionchange = 0
                d = -(1 / sig[3]) * np.log(
                    np.random.random()
                )  # the distance neutron goes before interaction
                # print(d,theta)
                # Check distance for nearest surface
                # ------------------------------------------
                a = 1
                b = 2 * (x[-1] * np.cos(theta) + y[-1] * np.sin(theta))
                c = x[-1] ** 2 + y[-1] ** 2 - R_FUEL**2
                delta = b**2 - 4 * a * c
                df = []
                d_pos = []
                if delta >= 0:
                    df1 = (-b - delta**0.5) / (2 * a)
                    df.append(df1)
                    df2 = (-b + delta**0.5) / (2 * a)
                    df.append(df2)
            else:
                # print("delta cannot be negative")
                break
            for k in range(len(df)):
                if df[k] > O_SMALL:
                    d_pos.append(df[k])
            d_pos.sort()
            # print(d)
            # print(df)
            dmin = d_pos[0]
            # print(dmin)
            if d >= dmin:
                # Neutron is leaving the fuel region(0)
                # and entering the cladding region(1)

                # print("fuel -> cladding")
                FuelSurfNeuNum[CalcGroup(Energy)] = (
                    FuelSurfNeuNum[CalcGroup(Energy)] + 1
                )
                regionchange = 1
                surface = 1
                region = 1
                x.append(x[-1] + dmin * np.cos(theta))
                y.append(y[-1] + dmin * np.sin(theta))
                plt.plot(x[-2:], y[-2:], "-y")
            else:
                # Neutron is interacting at fuel region
                # print("interaction in fuel")
                interaction = 1
                x.append(
                    x[-1] + d * np.cos(theta)
                )  # x coordinate of projected interaction point
                y.append(
                    y[-1] + d * np.sin(theta)
                )  # y coordinate of projected interaction point
                plt.plot(x[-2:], y[-2:], "-y")

            # =========================================================#
            # Cladding Region #
            # =========================================================#
            if region == 1:
                # Zircaloy Cladding
                A = ZIRC_A  # Mass Number(A) of Zirconium
                density = ZIRC_RHO  # g / cc
                # print("cladding(Zirconium)")
                if regionchange == 0:
                    # print("new theta")
                    theta = 2 * np.pi * np.random.random()  # sample new direction angle
                else:
                    # print("same theta")
                    theta = theta  # keep direction angle same
                regionchange = 0
                d = -(1 / sig[3]) * np.log(
                    np.random.random()
                )  # the distance neutron goes before interaction
                # print(d,theta)
                # Check distance for nearest surface

                a = 1
                b = 2 * (x[-1] * np.cos(theta) + y[-1] * np.sin(theta))
                c_in = x[-1] ** 2 + y[-1] ** 2 - R_CLAD_IN**2
                c_out = x[-1] ** 2 + y[-1] ** 2 - R_CLAD_OUT**2
                delta_in = b**2 - 4 * a * c_in
                delta_out = b**2 - 4 * a * c_out
                dc = []
                d_pos = []
                # =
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
                        # print("delta_out cannot be negative")
                        break
                else:
                    # print("no intersection with cladding inner surface")
                    dc1 = O_BIG
                    dc2 = O_BIG
                    if delta_out >= 0:
                        dc3 = (-b - delta_out**0.5) / (2 * a)
                        dc.append(dc3)
                        dc4 = (-b + delta_out**0.5) / (2 * a)
                        dc.append(dc4)
                    else:
                        # print("delta_out cannot be negative")
                        break
                for k in range(len(dc)):
                    if dc[k] > 1e-9:
                        d_pos.append(dc[k])
                d_pos.sort()
                # print(d)
                # print(dc)
                dmin = d_pos[0]
                # print(dmin)
                if d >= dmin:
                    # Neutron is leaving the cladding region(1)
                    CladSurfNeuNum[CalcGroup(Energy)] = (
                        CladSurfNeuNum[CalcGroup(Energy)] + 1
                    )
                    regionchange = 1
                    if dmin == dc1 or dmin == dc2:
                        # print("cladding -> fuel")
                        region = 0
                        surface = 1
                    elif dmin == dc3 or dmin == dc4:
                        # print("cladding -> moderator")
                        region = 2
                        surface = 1
                    x.append(x[-1] + dmin * np.cos(theta))
                    y.append(y[-1] + dmin * np.sin(theta))
                    plt.plot(x[-2:], y[-2:], "-y")
                else:
                    # Neutron is interacting at cladding region
                    # print("interaction in cladding")
                    interaction = 1
                    x.append(x[-1] + d * np.cos(theta))  # x
                    # coordinate of projected interaction point
                    y.append(y[-1] + d * np.sin(theta))  # y
                    # coordinate of projected interaction point
                    plt.plot(x[-2:], y[-2:], "-y")

            # =========================================================#
            # Moderator Region #
            # =========================================================#
            if region == 2:
                # H2O Moderator
                A = WATER_A  # Mass Number(A) of H
                density = WATER_RHO  # g/cc
                # print("moderator(water)")
                if regionchange == 0:
                    # print("new theta")
                    theta = 2 * np.pi * np.random.random()  #
                    # sample new direction angle
                else:
                    # print("same theta")
                    theta = theta  #
                    # keep direction angle same

                regionchange = 0
                d = -(1 / sig[3]) * np.log(np.random.random())  #
                # the distance neutron goes before interaction
                # print(d, theta)
                # Check distance for nearest surface
                # ------------------------------------------
                # --
                a = 1
                b = 2 * (x[-1] * np.cos(theta) + y[-1] * np.sin(theta))
                c_out = x[-1] ** 2 + y[-1] ** 2 - R_CLAD_OUT**2
                delta_out = b**2 - 4 * a * c_out
                dm = []
                d_pos = []
                if delta_out >= 0:
                    dm1 = (-b - delta_out**0.5) / (2 * a)
                    dm.append(dm1)
                    dm2 = (-b + delta_out**0.5) / (2 * a)
                    dm.append(dm2)
                    dm3 = (PITCH / 2 - x[-1]) / np.cos(theta)  #
                    # distance to right boundary
                    dm.append(dm3)
                    dm4 = (PITCH / 2 - y[-1]) / np.sin(theta)  #
                    # distance to top boundary
                    dm.append(dm4)
                    dm5 = (-PITCH / 2 - x[-1]) / np.cos(theta)  #
                    # distance to left boundary
                    dm.append(dm5)
                    dm6 = (-PITCH / 2 - y[-1]) / np.sin(theta)  #
                    # distance to bottom boundary
                    dm.append(dm6)
                else:
                    # print("no intersection with cladding
                    # outer surface")
                    dm1 = O_BIG
                    dm2 = O_BIG
                    dm3 = (PITCH / 2 - x[-1]) / np.cos(theta)  #
                    # distance to right boundary
                    dm.append(dm3)
                    dm4 = (PITCH / 2 - y[-1]) / np.sin(theta)  #
                    # distance to top boundary
                    dm.append(dm4)
                    dm5 = (-PITCH / 2 - x[-1]) / np.cos(theta)  #
                    # distance to left boundary
                    dm.append(dm5)
                    dm6 = (-PITCH / 2 - y[-1]) / np.sin(theta)  #
                    # distance to bottom boundary
                    dm.append(dm6)
                for k in range(len(dm)):
                    if dm[k] > 1e-9:
                        d_pos.append(dm[k])
                d_pos.sort()
                # print(d)
                # print(dm)
                dmin = d_pos[0]
                # print(dmin)
                if d >= dmin:
                    # Neutron is leaving the moderator region(2)
                    regionchange = 1
                    x.append(x[-1] + dmin * np.cos(theta))
                    y.append(y[-1] + dmin * np.sin(theta))
                    plt.plot(x[-2:], y[-2:], "-y")
                    if dmin == dm1 or dmin == dm2:
                        # print("moderator -> cladding")
                        region = 1
                    elif dmin == dm3:
                        # print("leaving from right boundary")
                        if abs_wall:
                            alive = 0
                        boundary = 1
                        Leakage = Leakage + 1
                        # print("appeared from left boundary")
                        x.append(-x[-1])
                        y.append(y[-1])
                    elif dmin == dm4:
                        # print("leaving from top boundary")
                        if abs_wall:
                            alive = 0
                        boundary = 1
                        Leakage = Leakage + 1
                        # print("appeared at bottom boundary")
                        x.append(x[-1])
                        y.append(-y[-1])
                    elif dmin == dm5:
                        # print("leaving from left boundary")
                        if abs_wall:
                            alive = 0
                        boundary = 1
                        Leakage = Leakage + 1
                        # print("appeared at right boundary")
                        x.append(-x[-1])
                        y.append(y[-1])
                    elif dmin == dm6:
                        # print("leaving from bottom boundary")
                        if abs_wall:
                            alive = 0
                        boundary = 1
                        Leakage = Leakage + 1
                        # print("appeared at top boundary")
                        x.append(x[-1])
                        y.append(-y[-1])
                else:
                    # Neutron is interacting at moderator region
                    # print("interaction in cladding")
                    interaction = 1
                    x.append(x[-1] + d * np.cos(theta))  # x
                    # coordinate of projected interaction point
                    y.append(y[-1] + d * np.sin(theta))  # y
                    # coordinate of projected interaction point
                    # plt.plot(x[-2:], y[-2:], '-y')

            # =========================================================#
            # Interactions #
            # =========================================================#
            if interaction == 1:
                interaction = 0
                interaction_point_x.append(x[-1])
                interaction_point_y.append(y[-1])
                # Find interaction type with MC
                rnd = np.random.random()
                if rnd <= (sig[0] / sig[3]):
                    # print("Fission")
                    Fission += 1
                    alive = 0
                    if np.random.random() < 0.5:
                        nf = 2
                    else:
                        nf = 3

                    Neutrons_Produced += nf

                    ######### chain reaction  ########
                    if chain:
                        Neutrons_Number += nf
                        theta1 = np.append(theta1, theta1[i] * np.ones(nf))
                        r = np.append(r, r[i] * np.ones(nf))
                        Neutrons_Energy = np.append(
                            Neutrons_Energy, maxwell.rvs(size=nf)
                        )
                    ###################################

                elif (sig[0] / sig[3]) < rnd and rnd <= ((sig[0] + sig[1]) / sig[3]):
                    # print("Capture")
                    Capture += 1
                    alive = 0
                else:
                    # print("Scattering")
                    Scattering += 1
                    # =====================
                    # Neutron Slowing Down
                    # =====================
                    ksi = 1 + np.log((A - 1) / (A + 1)) * (A - 1) ** 2 / (
                        2 * A
                    )  # Collision Energy Loss Parameter
                    E.append(
                        E[-1] * np.exp(-ksi)
                    )  # Average Energy of Neutron after collision
                    Energy = E[-1]
                    # plt.plot(interaction_point_x,interaction_point_y,'*r')

        # =========================================================#
        # Iterator end #
        # =========================================================#

    # save the time at this point
    end_time = time.time()

    # =========================================================#
    # Plotting Geometry #
    # =========================================================#
    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_FUEL, fill=False))
    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_CLAD_IN, fill=False))
    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_CLAD_OUT, fill=False))
    plt.gcf().gca().add_artist(
        plt.Rectangle((-PITCH / 2, -PITCH / 2), width=PITCH, height=PITCH, fill=False)
    )
    plt.xlim(-1, 1)
    plt.ylim(-1, 1)

    # Neutron Flux Spectrum
    A = np.pi * R_FUEL**2
    c = Neutrons_Number * 10  # scaling factor
    x1 = ENERGY_GROUPS
    y1 = np.array(FuelSurfNeuNum) / np.array(A * c)
    x2 = np.linspace(0, 30, 500)
    y2 = 0.453 * np.sinh((2.29 * x2) ** 0.5) * np.exp(-x2 * 1.036)
    plt.figure()
    # plt.plot(x1, y1, x2, y2)
    plt.xlabel("Energy (MeV)")
    plt.ylabel("Flux (n/cm2/s)")
    plt.plot(x1, y1, "-b", label="Qualifying")
    plt.plot(x2, y2, "-r", label="Watt")
    plt.legend(loc="upper right")

    # =========================================================#
    # Results #
    # =========================================================#
    Absorption = Fission + Capture
    Neutrons_Lost = Absorption + Leakage
    Leakage_in = 0  # Leakage  # neutrons leaked into the system
    nu = Neutrons_Produced / Fission
    keff = (Neutrons_Produced + Leakage_in) / Neutrons_Lost
    Interactions = Scattering + Absorption
    print(
        "Number of Neutrons.......................= ", Neutrons_Number
    )  # Number of initial neutrons
    print(
        f"Calculation speed.(neutrons/s)...........= {Neutrons_Number/(end_time - start_time):.1f}"
    )
    print(f"Number of Interactions...................= {Interactions}")
    print(f"Number of Scattering Events..............= {Scattering}")
    print(f"Number of Absorption Events..............= {Absorption}")
    print(f"  Number of Capture Events...............= {Capture}")
    print(f"  Number of Fission Events...............= {Fission}")
    print(
        f"Average nu...............................= {nu:.3f}"
    )  # Average number of neutrons produced per fission
    print(f"Number of Neutrons Produced by Fission...= {Neutrons_Produced}")
    print(f"Number of Neutrons Leaked from System....= {Leakage}")
    print(f"Number of Neutrons Leaked into System....= {Leakage_in}")
    print(f"Effective Multiplication Factor(keff)....= {keff:.3f}")
    plt.show()

    ############################################
    return
