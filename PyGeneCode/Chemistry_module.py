
# proteins
# promoter regions
# binding functions 
# chemical signaling functions



from re import X
import Gene_module as gm

import numpy as np

## Genomoe ---> Metabolic Space ------> Function Space

universalChargeToMassConstant = 1.5               # the higher the value the more the global charge will negatively affect stability values 

#microMolDecompThresholdMod = 2                   # the closer to 1 the less separation events there will be aka enzyme cleavage 

#elementDecompThresholdMod = 4                    # 

stabilityToKineticsConversionFactor = 0.2         # conversion factor for molecule stability kinetic energy bond tolerance 

periodicTable = []

micro_moleculePresets = []                        # rings, double bonds, triple bonds...  TYPE array of arrays of type int

macro_moleculePresets_Order1 = [] # TYPE array of arrays of type int                               [ [int,int],[int,int],[int,int],[int,int] ]
macro_moleculePresets_Order2 = [] # TYPE array of arrays of type tuple (int : Index, int : Order)  [ *mol0*[ *submol0*(int,int),*submol1*(int,int),*submol2*(int,int),*submol3*(int,int) ] ,*mol1*[(int,int),(int,int)],[(int,int),(int,int)],[(int,int),(int,int),(int,int)] ]
macro_moleculePresets_Order3 = [] # same as above
macro_moleculePresets_Order4 = [] # same as above

macroMolCounter = 0
macroMolCounterLog = []

MacroMoleculeMax = 100

velocityMin = 1
velocityMax = 24

kineticEnergyMin = 0.5
kineticEnergyMax = 256

integrationEvents = 0
separationEvents  = 0

#integrationEvent_StructureLog = []
#separationEvent_StructureLog  = []

subAtomic_MassPerParticle = 1.5                               # higher value will make elements have a larger radious per unit mass, and higher mass
fieldMassDensityThreshold = 4                                 # higher value will make elements have a larger radious per unit mass

energyLevelInterval = 0.2                                     # descrete energy level intervals for elementary particles

bindingEnergyDifferenceTreshold = 5                           # the higher the value, the greater the possible number of molecule binding points

microMolCounter = 0

maxMoleculeMass = 10000

colapseThreshold = 0

#-----------------------------------------------##

tempRanges = [ 2 ]

#-----------------------------------------------##

universalMoleculeInteractionMatrix = []                      # temperature ranges [ Molcol_ID [ Molrow_ID [ ] ] ]

macro_molecule_Global = []

macro_molecule_Derived_TempSpecific = []                     # temperature ranges [ order [ molecule [ ] ] ]



def Generate_PeriodicTable( elementPairCount : int ):

    mass = 0

    particleDiameter = 1

    for x in range( elementPairCount ):

        mass += subAtomic_MassPerParticle

        if mass > fieldMassDensityThreshold * particleDiameter * particleDiameter:
            particleDiameter += 1

        charge = particleDiameter * np.sin( (mass / subAtomic_MassPerParticle) * particleDiameter )

        intCnt = charge / energyLevelInterval

        charge =  np.floor(intCnt) * energyLevelInterval
        
        #print(" Element : ")
        #print("     mass    : " + str(mass))
        #print("     charge  : " + str(charge))
        #print("     radious : " + str(particleDiameter/2))

        periodicTable.append(element (mass, charge , particleDiameter/2) )
        periodicTable.append(element (mass, -charge , particleDiameter/2) ) # Generate_PeriodicTable
        


def Generate_moleculePresets( countMicro : int , countMacro_ord1 : int , countMacro_ord2 : int  , countMacro_ord3 : int  , countMacro_ord4 : int , ChanceMonoElementMicroMol_0_10_ : int  ):
    
    # generate micro molecule Presets
    for x in range( countMicro ): 
         
         tempArray = []
         
         molSize = np.random.random_integers(2,6)

         if molSize > 3 and np.random.random_integers(0,1) == 0:
            molSize = np.random.random_integers(2,3)

         if np.random.random_integers(0,10) > ChanceMonoElementMicroMol_0_10_ : ## multiple element molecule

             for x in range(molSize):

                elementIndex = np.random.random_integers(0,len(periodicTable) - 1)
                
                tempArray.append( elementIndex )
                
         else:                                   ## fixed element molecule
            
             elementIndex = np.random.random_integers(0,len(periodicTable) - 1)
             
             for x in range(molSize):

                 tempArray.append( elementIndex )
                                      
         micro_moleculePresets.append( Molecule(tempArray) )  
  
    # generate macro molecule Presets
        
    for x in range( countMacro_ord1 ):
        
        tempArray = []
        
        molSize = 2

        if np.random.random_integers(0,10) > ChanceMonoElementMicroMol_0_10_: ## multiple microMol molecule
             
             for x in range(molSize):

                microMolIndex  = np.random.random_integers(0,len(micro_moleculePresets)-1)
                
                tempArray.append( microMolIndex )
                
        else:                                                                ## mono microMol molecule
             
             microMolIndex = np.random.random_integers(0,len(micro_moleculePresets)-1)
             
             for x in range(molSize):
                
                tempArray.append( microMolIndex )

        macro_moleculePresets_Order1.append( tempArray ) 

        macro_molecule_Global.append( MacroMoleculeGenerator('ord1',tempArray) )

    for x in range( countMacro_ord2 ):

        tempArray = []
        
        molSize = np.random.random_integers(3,4)
        currentSize = 0

        ## tuple (int : Index, int : Order)

        for x in range(molSize): 
            
            if  np.random.random_integers(0,1) == 0:      ## use a random mono

                moleculeIndex = np.random.random_integers(0,len(micro_moleculePresets)-1)
                elementIndex = np.random.random_integers(0,len(periodicTable)-1)
                currentSize += 1
                tempArray.append( (moleculeIndex,0) )     ## tuple (int : Index, int : Order)

            else:                                         ## use a doubleBond

                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order1)-1)
                currentSize += 2
                tempArray.append( (moleculeIndex,1) )     ## tuple (int : Index, int : Order)

            if molSize <= currentSize:
                break

        macro_moleculePresets_Order2.append( tempArray ) 

        print("-------")
        print(tempArray)
        macro_molecule_Global.append( MacroMoleculeGenerator('ord2',tempArray) )

    for x in range( countMacro_ord3 ):
        tempArray = []

        molSize = np.random.random_integers(5,8)
        currentSize = 0

        ## tuple (int : Index, int : Order)

        for x in range(molSize): 

            rng = np.random.random_integers(0,2)

            if  rng == 0:      ## use a random mono

                moleculeIndex = np.random.random_integers(0,len(micro_moleculePresets)-1)
                elementIndex = np.random.random_integers(0,len(periodicTable)-1)
                currentSize += 1
                tempArray.append( (moleculeIndex,0) )     ## tuple (int : Index, int : Order)

            elif rng == 1:     ## use a doubleBond

                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order1)-1)
                currentSize += 2
                tempArray.append( (moleculeIndex,1) )     ## tuple (int : Index, int : Order)

            else:              ## use a tripleBond or QuadRing                    

                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order2)-1)

                currentSize += len(macro_moleculePresets_Order2[moleculeIndex])
                tempArray.append( (moleculeIndex,2) )     ## tuple (int : Index, int : Order)

            if molSize <= currentSize:
                break

        macro_moleculePresets_Order3.append( tempArray ) 
        macro_molecule_Global.append( MacroMoleculeGenerator('ord3',tempArray) )

    for x in range( countMacro_ord4 ):
        tempArray = []

        molSize = np.random.random_integers(9,12)
        currentSize = 0

        ## tuple (int : Index, int : Order)
       
        for x in range(molSize): 

            rng = np.random.random_integers(0,3)

            if  rng == 0:      ## use a random mono
                moleculeIndex = np.random.random_integers(0,len(micro_moleculePresets)-1)
                elementIndex = np.random.random_integers(0,len(periodicTable)-1)
                currentSize += 1
                tempArray.append( (moleculeIndex,0) )     ## tuple (int : Index, int : Order)

            elif rng == 1:     ## use a double 

                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order1)-1)
                currentSize += 2
                tempArray.append( (moleculeIndex,1) )     ## tuple (int : Index, int : Order)

            elif rng == 2:     ## use a triple or Quad                     

                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order2)-1)

                currentSize += len(macro_moleculePresets_Order2[moleculeIndex])
                tempArray.append( (moleculeIndex,2) )     ## tuple (int : Index, int : Order)

            else:              ## use a penta hexa hepta or octo        
                 
                moleculeIndex = np.random.random_integers(0,len(macro_moleculePresets_Order3)-1)

                currentSize += len(macro_moleculePresets_Order3[moleculeIndex])
                tempArray.append( (moleculeIndex,3) )     ## tuple (int : Index, int : Order)

            if molSize <= currentSize:
                break

        macro_moleculePresets_Order4.append( tempArray )  
        macro_molecule_Global.append( MacroMoleculeGenerator('ord4',tempArray) )  # Generate_moleculePresets

def MacroMoleculeGenerator(order : str, data): # order : 'ord1' 'ord2' 'ord3' 'ord4' 
    
    globalCharge = 0                  # sum charge
    mass = 0                  # sum charge
    massArray    = []                         # sum mass
    molLen = 0
    chargeArray  = []
    molIconArray = []
    sigArray     = []

    if order == 'ord1':

        print("> ord1 molecule ")
        
        #print("..." + str(data))
        globalCharge = micro_moleculePresets[ data[0] ].globalCharge + micro_moleculePresets[ data[1] ].globalCharge
        mass         = micro_moleculePresets[ data[0] ].mass + micro_moleculePresets[ data[1] ].mass
        massArray.append(micro_moleculePresets[ data[0] ].mass)
        massArray.append(micro_moleculePresets[ data[1] ].mass)
        chargeArray.append(micro_moleculePresets[ data[0] ].globalCharge)
        chargeArray.append(micro_moleculePresets[ data[1] ].globalCharge)
        molLen = 2
        molIconArray.append(micro_moleculePresets[ data[0] ].moleculeIcon)
        molIconArray.append(micro_moleculePresets[ data[1] ].moleculeIcon)
        sigArray.append( micro_moleculePresets[ data[0] ].id )
        sigArray.append( micro_moleculePresets[ data[1] ].id )


    elif order == 'ord2':
        print("> ord2 molecule ")  
       
        #[ *submol0*(int,int) , *submol1*(int,int) , *submol2*(int,int) , *submol3*(int,int) ]

        subMolList = []

        for x in data: # each sub-molecule in the macro molecule chain   
           # x = (int : Index, int : Order) 
           if x[1] == 0:
               subMolList.append(   x[0] )
           elif x[1] == 1:
              
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )

        for x in subMolList:
            
          print(x)

        for x in subMolList:

             globalCharge += micro_moleculePresets[ x ].globalCharge
             
             mass         += micro_moleculePresets[ x ].mass
             
             massArray.append(micro_moleculePresets[ x ].mass)
             
             chargeArray.append(micro_moleculePresets[ x ].globalCharge)

             molLen += 1

             molIconArray.append(micro_moleculePresets[ x ].moleculeIcon)

             sigArray.append(micro_moleculePresets[ x ].id)

    elif order == 'ord3':
        print("> ord3 molecule ")

        #[ *submol0*(int,int) , *submol1*(int,int) , *submol2*(int,int) , *submol3*(int,int) ]

        subMolList = []

        for x in data: # each sub-molecule in the macro molecule chain   
           # x = (int : Index, int : Order) 

           if x[1] == 0:

               subMolList.append( x[0] )

           elif x[1] == 1:
              
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )

           elif x[1] == 2:

               for y in macro_moleculePresets_Order2[ x[0] ]:

                        if   y[1] == 0:

                            subMolList.append(   x[0] )

                        elif y[1] == 1:

                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )       

                     

        for x in subMolList:

             globalCharge += micro_moleculePresets[ x ].globalCharge
             
             mass         += micro_moleculePresets[ x ].mass
             massArray.append(micro_moleculePresets[ x ].mass)
             chargeArray.append(micro_moleculePresets[ x ].globalCharge)

             molLen += 1

             molIconArray.append(micro_moleculePresets[ x ].moleculeIcon)

             sigArray.append(micro_moleculePresets[ x ].id)
            
    elif order == 'ord4':
        print("> ord4 molecule ")

               #[ *submol0*(int,int) , *submol1*(int,int) , *submol2*(int,int) , *submol3*(int,int) ]

        subMolList = []

        for x in data: # each sub-molecule in the macro molecule chain   
           # x = (int : Index, int : Order) 

           if x[1] == 0:

               subMolList.append( x[0] )

           elif x[1] == 1:
              
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
               subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )

           elif x[1] == 2:

               for y in macro_moleculePresets_Order2[ x[0] ]:

                        if   y[1] == 0:

                            subMolList.append(  x[0] )

                        elif y[1] == 1:

                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )       
            
           elif x[1] == 3:

               for y in macro_moleculePresets_Order2[ x[0] ]:

                        if   y[1] == 0:

                            subMolList.append(   x[0] )

                        elif y[1] == 1:

                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
                            subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )       
                        
                        elif y[1] == 2:

                             for z in macro_moleculePresets_Order2[ x[0] ]:

                                    if   z[1] == 0:

                                        subMolList.append(   x[0] )

                                    elif z[1] == 1:

                                        subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [0] )
                                        subMolList.append(  macro_moleculePresets_Order1[ x[0] ] [1] )             

        for x in subMolList:

             globalCharge += micro_moleculePresets[ x ].globalCharge
             
             mass         += micro_moleculePresets[ x ].mass
             massArray.append(micro_moleculePresets[ x ].mass)
             chargeArray.append(micro_moleculePresets[ x ].globalCharge)

             molLen += 1

             molIconArray.append(micro_moleculePresets[ x ].moleculeIcon)

             sigArray.append(micro_moleculePresets[ x ].id)
            
    print(" > mass: " + str(mass) + " globalCharge: " + str(globalCharge) + " molLen: " + str(molLen))

    return MacroMolecule( massArray , globalCharge , molLen , chargeArray , molIconArray , sigArray )  # MacroMoleculeGenerator     



class MacroMolecule: 
   
    def __init__( self , massArray , globalCharge  , molLen , chargeArray , molIconArray , signatureArray , parent1_ID = -1 , parent2_ID = -1):
        
        self.massArray = massArray

        self.mass = sum(massArray)

        self.chargeArray = chargeArray 

        self.globalCharge = round(globalCharge,1)



        self.molLen = molLen

        self.massDensity = self.mass / self.molLen


        # self.mass / ( self.mass + np.absolute( universalChargeToMassConstant * (self.globalCharge * self.globalCharge) ) )
        

        self.stabilityKernel    =  0.5 + (molLen/self.massDensity) + ( ( np.sin(molLen) * np.sin(molLen) ) * (molLen/self.massDensity) )
        
        self.molDecompTreshold  = self.stabilityKernel + ( self.molLen / (self.massDensity + np.absolute( universalChargeToMassConstant * ( self.globalCharge)) ) )
        ## higher molLen = chance for separation , higher mass = lower chance for separation , higher charge = lower chance for separation

        self.activationTreshold = self.stabilityKernel - (  np.absolute( universalChargeToMassConstant * (self.globalCharge ) )  / self.massDensity )
        ## higher the global charge the lower the chance of integration, at global charge 0, integration chance = 0, higher massDensity = lower integration chance

        self.elemDecompTreshold =  self.molDecompTreshold + ( self.massDensity )




        global macroMolCounter

        self.id = macroMolCounter

        macroMolCounter += 1
        


        self.signatureArray = signatureArray



        self.molIconArray = molIconArray

        self.parent1_ID = parent1_ID
        
        self.parent2_ID = parent2_ID



        print(" molLen : " + str(self.molLen) + " mass : " + str(self.mass))
        print(" colapseValue : " + str(self.mass/((self.molLen *self.molLen )/2))  )

        print() #init
        

    def Integrate(mol1,mol2):

        return [ MacroMolecule(mol1.massArray         + mol2.massArray,
                               mol1.globalCharge      + mol2.globalCharge,
                               mol1.molLen            + mol2.molLen,
                               mol1.chargeArray       + mol2.chargeArray,
                               mol1.molIconArray      + mol2.molIconArray,
                               mol1.signatureArray    + mol2.signatureArray, 
                               parent1_ID = mol1.id,
                               parent2_ID = mol2.id) ] #  Integrate
    
    def Separate(parentMol,startIndex,bindLen):

        # two mol case
        
        if parentMol.molLen == startIndex + bindLen:

            m1_massArray    = parentMol.massArray[:startIndex]
            m1_molLen       = startIndex
            m1_chargeArray  = parentMol.chargeArray[:startIndex]
            m1_molIconArray = parentMol.molIconArray[:startIndex]
            m1_globalCharge = sum(m1_chargeArray)
            m1_sigArray     = parentMol.signatureArray[:startIndex]


            m2_massArray    = parentMol.massArray[startIndex:]
            m2_molLen       = parentMol.molLen - startIndex
            m2_chargeArray  = parentMol.chargeArray[startIndex:]
            m2_molIconArray = parentMol.molIconArray[startIndex:]
            m2_globalCharge = sum(m2_chargeArray)
            m2_sigArray     = parentMol.signatureArray[startIndex:]


            if m2_molLen > 1 and m1_molLen > 1:
                return [            
                        MacroMolecule(m1_massArray   ,
                        m1_globalCharge ,
                        m1_molLen       ,
                        m1_chargeArray  ,

                        m1_molIconArray ,
                        m1_sigArray     ,
                        parent1_ID = parentMol.id,
                        ),
                        MacroMolecule(m2_massArray   ,
                        m2_globalCharge ,
                        m2_molLen       ,
                        m2_chargeArray  ,

                        m2_molIconArray ,
                        m2_sigArray     ,
                        parent1_ID = parentMol.id,
                        ) ]
            elif m2_molLen > 1:
                return [            
                        MacroMolecule(m2_massArray   ,
                        m2_globalCharge ,
                        m2_molLen       ,
                        m2_chargeArray  ,

                        m2_molIconArray ,
                        m2_sigArray     ,
                        parent1_ID = parentMol.id,
                        ),0 ]
            elif m1_molLen > 1:
                return [           
                        MacroMolecule(m1_massArray   ,
                        m1_globalCharge ,
                        m1_molLen       ,
                        m1_chargeArray  ,

                        m1_molIconArray ,
                        m1_sigArray     ,
                        parent1_ID = parentMol.id,
                        ),0 ]
            else:
                return [0,0]

        # three mol case

        else :
            
          
            m1_massArray    = parentMol.massArray[:startIndex]
            m1_molLen       = len(m1_massArray)
            m1_chargeArray  = parentMol.chargeArray[:startIndex]
            m1_molIconArray = parentMol.molIconArray[:startIndex]
            m1_globalCharge = sum(m1_chargeArray)
            m1_sig          = parentMol.signatureArray[:startIndex]

            m2_massArray    = parentMol.massArray[startIndex:bindLen]
            m2_molLen       = len(m2_massArray)
            m2_chargeArray  = parentMol.chargeArray[startIndex:bindLen]
            m2_molIconArray = parentMol.molIconArray[startIndex:bindLen]
            m2_globalCharge = sum(m2_chargeArray)
            m2_sig          = parentMol.signatureArray[startIndex:bindLen]

            m3_massArray    = parentMol.massArray[startIndex+bindLen:]
            m3_molLen       = len(m3_massArray)
            m3_chargeArray  = parentMol.chargeArray[startIndex+bindLen:]
            m3_molIconArray = parentMol.molIconArray[startIndex+bindLen:]
            m3_globalCharge = sum(m3_chargeArray)
            m3_sig          = parentMol.signatureArray[startIndex+bindLen:]

            slot_1 = 0
            slot_2 = 0
            slot_3 = 0

            if m1_molLen > 1:



                slot_1 = MacroMolecule(m1_massArray   ,
                        m1_globalCharge ,
                        m1_molLen       ,
                        m1_chargeArray  ,

                        m1_molIconArray ,
                        m1_sig,
                        parent1_ID = parentMol.id,
                        )
            if m2_molLen > 1:
                slot_2 = MacroMolecule(m2_massArray   ,
                        m2_globalCharge ,
                        m2_molLen       ,
                        m2_chargeArray  ,

                        m2_molIconArray ,
                        m2_sig,
                        parent1_ID = parentMol.id,
                        )               
            if m3_molLen > 1:
                slot_3 = MacroMolecule(m3_massArray   ,
                        m3_globalCharge ,
                        m3_molLen       ,
                        m3_chargeArray  ,

                        m3_molIconArray ,
                        m3_sig,
                        parent1_ID = parentMol.id,
                        )
            return [slot_1,slot_2,slot_3] #  Separate

    def CompareSignature( m1 , m2 ):
        result = True

        if len(m1.signatureArray) == len(m2.signatureArray):

            for x in range(m1.signatureArray) :

                if m2.signatureArray[x] != m1.signatureArray[x]:

                    result = False
                    break


        else:
            result = False

        return result # MacroMolecule


class Molecule:
 
    def __init__(self, element_Index_Array ):
        print(" --- New Mol --- ")
        print(element_Index_Array)

        self.mass = 0
        
        for x in range(len(element_Index_Array)):
            self.mass += periodicTable[ element_Index_Array[x] ].mass

        self.globalCharge = 0
      
        for x in range( len(element_Index_Array) ):
           
            self.globalCharge += periodicTable[ element_Index_Array[x] ].charge
        
        self.globalCharge = round(self.globalCharge,1)
        
        print(self.mass)
        print(self.globalCharge)

        self.stability = self.mass / ( self.mass + np.absolute(universalChargeToMassConstant * self.globalCharge))
        
        self.element_Index_Array_ = element_Index_Array # Molecule
        
        global microMolCounter

        self.moleculeIcon = "<" + str(len(element_Index_Array)) + "|" + str( self.globalCharge)[:4] + "|" +str(microMolCounter) + ">" # Molecule

        self.id = microMolCounter

        microMolCounter += 1 # Molecule

        print(" ----------- ") # Molecule

class element:

    def __init__(self,m:float,c:float,r:float):

         self.mass = m
         self.charge = c
         self.radious = r # element
    


def GeneToMolecule( gene_ : gm.gene ): 
    pass  # GeneToMolecule

def MacroMoleculeToMacroMoleculeInteraction( mol1 : MacroMolecule , mol2 : MacroMolecule , velocity1 = 0 , velocity2 = 0 , ke1 = 0 , ke2 = 0 ):

    # Charge Parity
    global separationEvents
    global integrationEvents

    chargeParity = mol1.globalCharge * mol2.globalCharge

    if chargeParity > 0:
        return ([0,0]," no match : same charge",()) ## molecules have the same charge , no possible interaction

    # Binding Afinity

    bindingModes = []
    bindingAffinity = []
    sameLenMol = False
    shorterMol = MacroMolecule
    longerMol = MacroMolecule
    retMacroMol = []

    possibleCombos = np.absolute( len(mol1.chargeArray) - len(mol2.chargeArray) ) + 1 

    if    mol1.molLen > mol2.molLen :
        shorterMol = mol2
        longerMol = mol1
    elif  mol1.molLen < mol2.molLen :
        shorterMol = mol1
        longerMol= mol2
    else : 
        shorterMol = mol1
        longerMol= mol2
        sameLenMol = True

    delta = 0
    

    for z in range(possibleCombos):

        bindCount = 0
        bindValue = 0

        for y in range(shorterMol.molLen): # iter longer mol
                    
            if shorterMol.chargeArray[y] * longerMol.chargeArray[y + delta] < 0    and    np.absolute( shorterMol.chargeArray[y] + longerMol.chargeArray[y + delta]) < bindingEnergyDifferenceTreshold :
                bindCount+=1
                bindValue+= shorterMol.chargeArray[y] * longerMol.chargeArray[y + delta]
            else :
                break

        if bindCount == shorterMol.molLen: 
            bindingModes.append (delta)
            bindingAffinity.append(bindValue)

        delta += 1

    #-----------------#

    bindingResultPairs = [] # (mol_1,mol_2)    Trivial 0 integration 1 Separation 2 MicroMolDecomp 3  ElementDecomp 4
   
    mol1_NKE = 0 # NKE : normalized kinetic energy 
    mol2_NKE = 0

    if velocity1 != 0 and velocity2 != 0 :
        mol1_NKE = stabilityToKineticsConversionFactor * (mol1.mass / 2) * (velocity1 * velocity1)

        mol2_NKE = stabilityToKineticsConversionFactor * (mol2.mass / 2) * (velocity2 * velocity2)

    else:
        mol1_NKE = stabilityToKineticsConversionFactor * ke1

        mol2_NKE = stabilityToKineticsConversionFactor * ke2

    
    collisionEnergy = mol1_NKE + mol2_NKE
    print()
    print(" collisionEnergy : " + str(collisionEnergy))
    print()
    print(" mol1.activationTreshold : "   + str(mol1.activationTreshold))
    print(" mol1.stabilityKernel : "      + str(mol1.stabilityKernel))
    print(" mol1.molDecompTreshold : "    + str(mol1.molDecompTreshold))
    print()
    print(" mol2.activationTreshold : " + str(mol2.activationTreshold))
    print(" mol2.stabilityKernel : "    + str(mol2.stabilityKernel))
    print(" mol2.molDecompTreshold : "  + str(mol2.molDecompTreshold))
    print()


    if  collisionEnergy < mol1.stabilityKernel and collisionEnergy < mol2.stabilityKernel and collisionEnergy > mol2.activationTreshold and collisionEnergy > mol1.activationTreshold  :
            ## Integration

            for x in bindingModes:
             
                if x == 0:                                        # left side integration  BB-AAA
                 
                    if sameLenMol:
                        if  np.random.random_integers(0,1) == 0:
                            integrationEvents += 1
                            print("                match : ortho-pair ")
                            return ([1,1] , str( mol1.id ) + " - " +  str( mol2.id ) , MacroMolecule.Integrate(mol1,mol2))
                             

                        else:
                            integrationEvents += 1
                            print("                match : anti-pair ")
                            return ([1,1] , str( mol2.id ) + " - " +  str( mol1.id ) , MacroMolecule.Integrate(mol2,mol1))
                             

                    else:
                        integrationEvents += 1
                        print("                match : Left Side Integration : ")
                     
                        return ([1,1] , str( shorterMol.id ) + " - " +  str( longerMol.id ) , MacroMolecule.Integrate(shorterMol,longerMol))
                         
            
                elif x == np.absolute(mol1.molLen - mol2.molLen ):     # right side integration     AAA-BB
                
                    integrationEvents += 1
                    print("                match : Right Side Integration : ")
                    return ([1,1] , str( longerMol.id ) + " " +  str( shorterMol.id ) , MacroMolecule.Integrate( longerMol , shorterMol ))
                     
         
            return ([0,0],"match : No Edge Binding Site -> no Effect",())
    
    else : 
   
        ret1  =""
        ret2  =""
        ret1code = 0
        ret2code = 0

        if   collisionEnergy < mol2.stabilityKernel :           
                ret2 = "match : no Effect"
                ret2code = 0
        elif sameLenMol == False and len(bindingModes) > 0 and mol2.molLen == longerMol.molLen and collisionEnergy >= mol2.stabilityKernel and collisionEnergy < mol2.molDecompTreshold :
                
                ret2 = "match : Separation"        
                ret2code = 2
                separationEvents += 1
                
                index = 0
                largestIndex = -1
                largestVal = 0

                for x in bindingAffinity:
                    
                    if x > largestVal:

                        largestIndex = index
                        largestVal = x

                    index+=1

                retMacroMol = MacroMolecule.Separate( mol2, bindingModes[largestIndex] , mol1.molLen )
        elif collisionEnergy >= mol2.stabilityKernel and collisionEnergy < mol2.activationTreshold :
                ret2 = "match : no Effect"
                ret2code = 0
        elif collisionEnergy >= mol2.molDecompTreshold and collisionEnergy < mol2.elemDecompTreshold :
                ret2 = "match : MicroMolDecomp"
                ret2code = 4
        elif collisionEnergy >= mol2.elemDecompTreshold :
                ret2 = "match : ElementDecomp"
                ret2code = 5
        else :
            ret2 = "error"
            ret2code = -1
            print("error : collisionEnergy : "  + str(collisionEnergy) + " mol2.stability : " + str(mol2.stabilityKernel))
            print("error : microMolDecompThresholdMod : "  + str(mol2.molDecompTreshold) + " elementDecompThresholdMod : " + str(mol2.elemDecompTreshold)) 


        if   collisionEnergy < mol1.stabilityKernel :           
                ret1 = "match : no Effect"
                ret1code = 0
        elif sameLenMol == False and len(bindingModes) > 0 and mol1.molLen == longerMol.molLen and collisionEnergy >= mol1.stabilityKernel and collisionEnergy < mol1.molDecompTreshold :
                ret1 = "match : Separation"        
                ret1code = 2
                separationEvents += 1
                
                index = 0
                largestIndex = -1
                largestVal = 0

                for x in bindingAffinity:
                    
                    if x > largestVal:

                        largestIndex = index
                        largestVal = x

                    index+=1

                retMacroMol = MacroMolecule.Separate( mol1, bindingModes[largestIndex] , mol2.molLen )
        elif collisionEnergy >= mol1.stabilityKernel and collisionEnergy < mol1.molDecompTreshold:
                ret1 = "match : no Effect"
                ret1code = 0
        elif collisionEnergy >= mol1.molDecompTreshold and collisionEnergy < mol1.elemDecompTreshold:
                ret1 = "match : MicroMolDecomp"
                ret1code = 3
        elif collisionEnergy >= mol1.elemDecompTreshold :
                ret1 = "match : ElementDecomp" 
                ret1code = 4
        else :
            ret1 = "error"
            ret1code = -1
            print("error : collisionEnergy : "  + str(collisionEnergy) + " mol1.stability : " + str(mol1.stabilityKernel)) 
            print("error : microMolDecompThresholdMod : "  + str(mol1.molDecompTreshold)  + " elementDecompThresholdMod : " + str(mol1.elemDecompTreshold)) 

        return ( [ret1code,ret2code], ret1 + " - " +  ret2 , retMacroMol )



    pass # MoleculeToMoleculeInteraction



def ComputeAllPossibleMolecules( ):

    #matrixTemp = []

    #def printMatrix(mat):
    #    for x in mat:
    #        for y in x:
    #            print("[" + str(y) + "]")


    global macro_molecule_Derived_TempSpecific     # temperature ranges [ order [ molecule [ ] ] ]
    global separationEvents 
    global integrationEvents
    mainIteratorArray = []
    subIteratorArray = []

    tempRangeCount = 0
    print(" len MacroMol " + str(len(macro_molecule_Global)))
    for x in macro_molecule_Global:

        print(" mass               : " + str(x.mass))
        print(" len                : " + str(x.molLen))
        print(" activationTreshold : " + str(x.activationTreshold))
        print(" stabilityKernel    : " + str(x.stabilityKernel))
        print(" molDecompTreshold  : " + str(x.molDecompTreshold))
        print()
    print()

    for x in macro_molecule_Global:
        print("mass : " + str(x.mass) + "  ID : " + str(x.id))

    for t in tempRanges:

        print(" ====================== Temperature Range " + str(t) + " ====================== ")
        
        macro_molecule_Derived_TempSpecific.append([])
        orderN = 0
        limit = 0
        prevMainIteratorArrayLen = 0
        exitCycle = False

        while orderN < 5:

            macroMolCounterLog.append(macroMolCounter)

            if exitCycle == False:

                print(" ====================== Order " + str(orderN) + " ====================== ")



                temp_NewMolArray = []

                if orderN == 0:
                    macro_molecule_Derived_TempSpecific[tempRangeCount].append([]) #append a new order

                    mainIteratorArray = macro_molecule_Global.copy()
                    subIteratorArray = macro_molecule_Global.copy()
                    limit = -1
                    prevMainIteratorArrayLen = len(mainIteratorArray)
                    print(len(mainIteratorArray))
                    print(len(subIteratorArray))
                    print()

                elif orderN > 0 and orderN < 6:



                    print("separation Events  : " + str(separationEvents))
                    print("integration Events : " + str(integrationEvents))
                    if orderN == 1:
                        print()
                        
                    if orderN == 2:
                        print()
                        
                    if orderN == 3:
                        print()
                        
                    if orderN == 4:
                        print()
                        
                    if orderN == 5:
                        print()
                    separationEvents = 0
                    integrationEvents = 0

                    limit = prevMainIteratorArrayLen

                    if len(macro_molecule_Derived_TempSpecific[tempRangeCount][-1]) == 0:
                        print(" ############################## EXIT CYCLE ")
                        exitCycle = True
                    else:
                        macro_molecule_Derived_TempSpecific[tempRangeCount].append([]) #append a new order
                    
                    mainIteratorArray = macro_molecule_Global.copy()
                    
                    for i in range(int(orderN)):
                        mainIteratorArray +=  macro_molecule_Derived_TempSpecific[tempRangeCount][i].copy()

                    print("len mainIter " + str(len(mainIteratorArray)))
                    print("len derived " + str( len( macro_molecule_Derived_TempSpecific[tempRangeCount][ int(orderN)-1 ] ) ) )

                    subIteratorArray = macro_molecule_Derived_TempSpecific[tempRangeCount][int(orderN)-1]
                    prevMainIteratorArrayLen = len(mainIteratorArray)




                    print()
            
                else:
                    print("Error")
                    pass

                if exitCycle == False:

                    

                    offset = 0
                    count = 0

                    print()
                    print( " Main Array Len : "  + str(len(mainIteratorArray)))

                    print( " Sub Array Len  : "  + str(len(subIteratorArray)))
                    print()

                    for x in range(len(mainIteratorArray) - 1):
                        print(" limit : " +str(limit))
                        print(" count : " + str(count))
                        if count > limit:
                             offset += 1
                        print(" offset : " + str(offset))
                        print(" subIteratorArray: " + str(len(subIteratorArray)) )
                        print(" mainIteratorArray: " + str(len(mainIteratorArray)) )

                        print()
                        count+=1

                        for y in range(len(subIteratorArray)-offset):

                                print("subIter " + str(y) + "/"+ str(len(subIteratorArray)))

                                #print(mainIteratorArray[x])
                                #print(subIteratorArray[y + offset])

                                #print(mainIteratorArray[x].molIconArray)
                                #print(subIteratorArray[y + offset].molIconArray)

                                print( " X : " + str(x) + " | Y : " + str(int(y+offset)) )
                                print(mainIteratorArray[x])
                                print(subIteratorArray[y + offset])

                                retvalCode,retvalStr,macroMol = MacroMoleculeToMacroMoleculeInteraction( mainIteratorArray[x] , subIteratorArray[y + offset]  , ke1 = t , ke2 = t )

                                #if retvalCode[0] == 1:
                                #    integrationEvent_StructureLog.append((x,y))

                                #elif retvalCode[0] == 2 or retvalCode[1] == 2:
                                #    separationEvent_StructureLog.append((x,y))

                                for h in macroMol:
                                    if h != 0:                                
                                        print( )
                                        print(" --------------------------------------------> New Macro Mol : ")
                                        print(h.molIconArray)
                                        print( )
                                        macro_molecule_Derived_TempSpecific[tempRangeCount][-1].append(h)


            
            orderN += 1
       
        print("===================================== Temp =================================================")
        for x in macro_molecule_Derived_TempSpecific[tempRangeCount]:   # iter temp
            print("------------------------------------- Order ------------------------------------------------")
            for y in x:                                 # iter order
                print(y.molIconArray)
                
        tempRangeCount += 1
        #for x in integrationEvent_StructureLog:

        #    ar1 = ""
        #    ar2 = ""

        #    for y in x[0].molIconArray:
        #        ar1 += "-" + y
        #    for y in x[1].molIconArray:
        #        ar2 += "-" + y

        #    print( ar1 + "     ::     " +  ar2 ) # ComputeOrderN_MacroMolecules




                 
