import numpy as np

def CrossSections(Energy,region):
    #=========================================================#
    # Energy Dependent Macroscopic Cross Section Data #
    #=========================================================#
    #Unit is 1/cm
    #sigma_x[EnergyGroup][Region]
    sigma_f=np.array([[1.05e-1,0,0],
    [5.96e-2,0,0],
    [6.02e-2,0,0],
    [1.06e-1,0,0],
    [2.46e-1,0,0],
    [2.50e-1,0,0],
    [1.07e-1,0,0],
    [1.28e+0,0,0],
    [9.30e+0,0,0],
    [2.58e+1,0,0]])

    sigma_c=np.array([[1.41e-6,1.71e-2,3.34e-6],
    [1.34e-3,7.83e-3,3.34e-6],
    [1.10e-2,2.83e-4,2.56e-7],
    [3.29e-2,4.52e-6,6.63e-7],
    [8.23e-2,1.06e-5,2.24e-7],
    [4.28e-2,4.39e-6,1.27e-7],
    [9.90e-2,1.25e-5,2.02e-7],
    [2.51e-1,3.98e-5,6.02e-7],
    [2.12e+0,1.26e-4,1.84e-6],
    [4.30e+0,3.95e-4,5.76e-6]])
    sigma_s=np.array([[2.76e-1,1.44e-1,1.27e-2],
    [3.88e-1,1.76e-1,7.36e-2],
    [4.77e-1,3.44e-1,2.65e-1],
    [6.88e-1,2.66e-1,5.72e-1],
    [9.38e-1,2.06e-1,6.69e-1],
    [1.52e+0,2.14e-1,6.81e-1],
    [2.30e+0,2.23e-1,6.82e-1],
    [2.45e+0,2.31e-1,6.83e-1],
    [9.79e+0,2.40e-1,6.86e-1],
    [4.36e+1,2.41e-1,6.91e-1]])
    sigma_t=sigma_f+sigma_c+sigma_s


    #=========================================================#
    # Energy Group #
    #=========================================================#
    #Unit is MeV
    Group_Energy=[3e+1, #Group0
    3e+0, #Group1
    3e-1, #Group2
    3e-2, #Group3
    3e-3, #Group4
    3e-4, #Group5
    3e-5, #Group6
    3e-6, #Group7
    3e-7, #Group8
    3e-8] #Group9
    for g in range(len(Group_Energy)):
        if Energy>=Group_Energy[g]:
            #Neutron in Group g
            group=g
            break
    #print(group,Energy)


    #=========================================================#
    # Cross Sections #
    #=========================================================#
    #Unit is 1/cm
    sig_f=sigma_f[group][region]
    sig_c=sigma_c[group][region]
    sig_s=sigma_s[group][region]
    sig_t=sigma_t[group][region]
    sig=[sig_f,sig_c,sig_s,sig_t]

    return sig