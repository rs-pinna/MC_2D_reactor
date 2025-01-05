from src.constants import *
import pandas as pd
import matplotlib.pyplot as plt


def neutron_log(self):
    self.output_log = pd.concat(
        [
            self.output_log,
            pd.DataFrame(
                [
                    {
                        "neutron": self.i,
                        "step": self.n_step,
                        "time": self.reactor_time,
                        "region": self.region,
                        "x": self.x_i,
                        "y": self.y_i,
                        "theta": self.theta_i,
                        "distance": self.real_d,
                        "speed": self.speed_i,
                        "energy": self.energy_i,
                        "interact_type": self.intertype,
                        "active_population": self.active_pop,
                    }
                ]
            ),
        ],
        ignore_index=True,
    )
    return None


def output_print(self):
    # =========================================================#
    # Results #
    # =========================================================#
    Absorption = self.Fission + self.Capture
    Neutrons_Lost = Absorption + self.Leakage
    Leakage_in = (
        1 - self.abs_coeff
    ) * self.Leakage  # Leakage  # neutrons leaked into the system
    nu = self.Neutrons_Produced / (self.Fission + O_SMALL)
    keff = (self.Neutrons_Produced + Leakage_in) / (Neutrons_Lost + O_SMALL)
    Interactions = self.Scattering + Absorption
    tot_fission_energy = self.Fission * URAN_FISSION_E
    power = tot_fission_energy / self.reactor_time
    losing_factor = (self.Capture + self.Leakage - Leakage_in) / (
        self.Neutrons_Produced
    )

    print(
        "Number of Neutrons.......................= ", self.Neutrons_Number
    )  # Number of initial neutrons
    print(
        f"Calculation speed.(neutrons/s)...........= {self.Neutrons_Number/(self.end_time - self.start_time + O_SMALL):.1f}"
    )
    print(f"Reactor time (seconds)...................= {self.reactor_time:.2f}")
    print(
        f"Avg neutron duration (seconds)...........= {self.reactor_time/self.Neutrons_Number:.3f}"
    )
    print(f"Number of Interactions...................= {Interactions}")
    print(f"Number of Scattering Events..............= {self.Scattering}")
    print(f"Number of Absorption Events..............= {Absorption}")
    print(f"  Number of Capture Events...............= {self.Capture}")
    print(f"  Number of Fission Events...............= {self.Fission}")
    print(
        f"Average nu...............................= {nu:.3f}"
    )  # Average number of neutrons produced per fission
    print(f"Number of Neutrons Produced by Fission...= {self.Neutrons_Produced}")
    print(f"Number of Neutrons Leaked from System....= {self.Leakage}")
    print(f"Number of Neutrons Leaked into System....= {Leakage_in:.0f}")
    print(f"Effective Multiplication Factor(keff)....= {keff:.6f}")
    print(f"Avg losing factor........................= {losing_factor:.3f}")


def plotting(self):
    plt.figure(figsize=(10, 10))

    # remove from the dataframe self.output_log the rows that have x or y equel to the precedding row
    plot_log = self.output_log.copy()
    plot_log.drop_duplicates(subset=["x", "y"], inplace=True)

    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_FUEL, fill=False))
    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_CLAD_IN, fill=False))
    plt.gcf().gca().add_artist(plt.Circle((0, 0), R_CLAD_OUT, fill=False))
    plt.gcf().gca().add_artist(
        plt.Rectangle((-PITCH / 2, -PITCH / 2), width=PITCH, height=PITCH, fill=False)
    )

    color_map = plt.get_cmap("jet")
    plt.xlim(-1, 1)
    plt.ylim(-1, 1)
    for i in range(plot_log.shape[0] - 1):
        if (plot_log.iloc[i].x != plot_log.iloc[i + 1].x) and (
            plot_log.iloc[i].y != plot_log.iloc[i + 1].y
        ):
            plt.plot(
                [plot_log.iloc[i].x, plot_log.iloc[i + 1].x],
                [plot_log.iloc[i].y, plot_log.iloc[i + 1].y],
                c=color_map(plot_log.iloc[i].energy),
            )

    plt.grid()
    plt.show()

    plt.figure()
    plt.plot(self.output_log["time"], self.output_log["active_population"])
    # plt.yscale("log")
    plt.xlabel("Time [s]")
    plt.ylabel("Active Neutron Population")
    plt.grid()
    plt.show()
    return None
