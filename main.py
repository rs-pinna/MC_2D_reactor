###########################################################
# 2D MONTE CARLO NEUTRON TRANSPORT CODE #
###########################################################

import sys

sys.path.append("src")

from src.reactor import Reactor

if __name__ == "__main__":

    reaction = Reactor(1000)
    reaction.main_neutron_loop()
