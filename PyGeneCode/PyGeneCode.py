
# main mod

import UI_module as uim
import DataStorage_module as dsm
import Chemistry_module as chem
import Simulation_module as sim
import numpy as np
import matplotlib.pyplot as plt

print(" init Sim ")

sim.startUpSimEnv( loadEnvID = 0 ,saveEnvID = 1)


metaData,molCountData,array4loop,array3loop,array2loop,dataSplicing,dataBinding = sim.activeOrganism.getOrganismData()

molData = sim.globalMoleculeArray

print(" init UI ")
app = uim.OrganismDisplay(metaData,molCountData,array4loop,array3loop,array2loop,dataSplicing,dataBinding,molData)


app.mainloop()

#def genSubAtomTable():
#    pass
#    #chem.Generate_PeriodicTable(8)
#def genMolPresets():
#    pass
#    #chem.Generate_moleculePresets(24,12,0,4,2,1)
#def computeAllInteractions():
#    pass
#    #chem.ComputeAllPossibleMolecules()

#retVars = []

#root , retVars = uim.CreateUI([],genSubAtomTable,genMolPresets,computeAllInteractions)

#chem.Generate_PeriodicTable(8)

#chem.Generate_moleculePresets(24,12,10,8,6,1)

#chem.ComputeAllPossibleMolecules()

#root.mainloop()