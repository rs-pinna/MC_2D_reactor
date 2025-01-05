# MC_2D_reactor
The Reactor class simulates the behavior of a nuclear reactor,
specifically the transport of neutrons within the reactor.
It uses a Monte Carlo method to track the interactions of neutrons
with the reactor's materials.
    - init: Initializes the reactor with a specified number of neutrons
    and sets various parameters, such as the chain reaction flag, absorption
    coefficient, and verbosity level.
    - main_neutron_loop: Simulates the neutron transport process, iterating over
    the specified number of neutrons and updating the reactor's state at each step.
    - neutron_life: Simulates the life of a single neutron, tracking its interactions
    with the reactor's materials and updating its position and energy.
    fuel, cladding, moderator: These methods simulate the behavior of the neutron
    within each of the reactor's regions (fuel, cladding, and moderator, respectively).
    - interact: Simulates the interaction of the neutron with the reactor's materials,
    including fission, capture, and inelastic scattering.