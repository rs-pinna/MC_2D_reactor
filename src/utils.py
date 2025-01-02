from src.constants import *
import pandas as pd


def neutron_log(self):
    self.output_log = pd.concat(
        [
            self.output_log,
            pd.DataFrame(
                [
                    {
                        "neutron": self.i,
                        "step": self.n_step,
                        "region": self.region,
                        "x": self.x[-1],
                        "y": self.y[-1],
                        "theta": self.theta_i,
                        "distance": self.d,
                        "speed": self.speed_i,
                        "energy": self.Energy,
                        "interact_type": self.intertype,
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
    print(
        "Number of Neutrons.......................= ", self.Neutrons_Number
    )  # Number of initial neutrons
    print(
        f"Calculation speed.(neutrons/s)...........= {self.Neutrons_Number/(self.end_time - self.start_time + O_SMALL):.1f}"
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
