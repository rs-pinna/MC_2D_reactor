def CalcGroup(Energy):
    # Unit is MeV
    Group_Energy = [
        3e1,  # Group0
        3e0,  # Group1
        3e-1,  # Group2
        3e-2,  # Group3
        3e-3,  # Group4
        3e-4,  # Group5
        3e-5,  # Group6
        3e-6,  # Group7
        3e-7,  # Group8
        3e-8,
    ]  # Group9

    for g in range(len(Group_Energy)):
        if Energy >= Group_Energy[g]:
            # Neutron in Group g
            group = g
            break
    return group
