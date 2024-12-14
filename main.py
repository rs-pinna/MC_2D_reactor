###########################################################
# 2D MONTE CARLO NEUTRON TRANSPORT CODE #
###########################################################
# add folder source to path
import sys

sys.path.append("src")

from src.iterator import MC_2D_reactor
from src.reactor import Reactor

if __name__ == "__main__":
    # MC_2D_reactor(2000)

    reaction = Reactor(2000)
    reaction.main_neutron_loop()
