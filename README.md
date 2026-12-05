# PyGene
Evolution Simulation. It runs on a substrate of a simulated chemistry system with proxy interactions that stand in for real molecule interaction, metabolic pathways are computed and depend on global pre computed molecule space and what genes and promoters each cell has.

Some implementations dont match exactly what is in the GeneSim.id diagram file.
Such as: molecule interactions, GeneSim.py specifies molecules interact in strict strong binding or cleavage/separation combinations, but there are more molecule 
interaction types in the code, one interaction type that is yet to be implemented is a reversible binding, akin to the way the transport molecules bind to smaller molecules but can unbind at any point in time. This temporary binding interaction needs a separate molecule array to old its transition data, OR, it can be implemented into the molecule interaction matrix as a new type of interaction.

Genes are activated by promoters and code for molecules, however the way genes code for molecules is through a hashing function , Gene.code -> hashFunction -> moleculeID.
The hashFunction has a greater output domain than the globalMoleculeArray length, because it serves as a proxy for genes that do not code for functional proteins, when the output of HashFunction(Gene.code) > globalMoleculeArray the gene has no real output when its promoter is activated, THIS IS INTENDED.

A system for viewing specific cell data is also present, such that the user can see what matabolic pathways a cell has and what genes produce which molecules, and 
a time view of mlecule concentrations.
