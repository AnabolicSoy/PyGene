
# agent object
# agent prpoperties and interaction functions
# environment object
# environment interaction functions



from ast import Pass
from re import search
from struct import pack
import matplotlib.pyplot as plt
import arcade as arc

import hashlib

import numpy as np
import matplotlib as mplot
import os 
import copy

import openpyxl as opx

import pickle


##-----------------------------------##

reactionChance = 0.05

separationChance_0_10 = 2

reactionChanceMod = 2.5    # linear reduction , used to compute the gradient and basal chance

rcm2 = 5                 # linear reduction mod2, used to increase the reaction chance rate without going over the gradient, 
                         # if value is set too low then the real gradient may not reach the expected/ideal gradient
                         # if the value is too high then the first iterations of each order will be responsible for the majority of interactions


separationIntegrationModPerOrder = 0.5 

##----------------- genetic hashing ------------------##

remapTreshold = 100       # this makes it so that the genetic hashing algorithm will remap the 
                          # valid output onto this restricted subspace of the global molecule array
                          # remapTreshold has to be lower than the global molecule array

##----------------------------------------------------##

baseMoleculeCount = 20

moleculeCounter = 0

orderCount = 5

moleculeCountLog  = []

reversalCounter = 0

##---------------- organism specific -------------------##

# this has to be ported into the organism class

proteinCodingGene_Count = 0

promoterGene_Count = 0

##-----------------------------------------------##

baseMoleculeArray = []

derivedMoleculesArray = []

moleculeReactionMatrix = []

globalMoleculeArray = []

interactionMatrix = [] ##  symetrical matrix, pair wise interactions ( id [] , stoichiometry_1 , stoichiometry_2,  )

## interactionMatrix[x] : ( [n] , 1-4 , 1-4 ) : integrationType bcs len(id) == 1 and stoichiometry values > 0
## interactionMatrix[x] : ( [n,m] , 1-4 , 1-4 ) : separationType bcs len(id) >= 2 and stoichiometry values > 0
## interactionMatrix[x] : ( [n] or [n,m] , 0 , 0 ) :  and stoichiometry values == 0
# FOR INTERACTION MATRICIES WHEN THE STOICHIOMETRY VALUES == 0 THEN IT IS A REGRESSION TYPE

##-----------------------------------------------##






##---------------- Class Def -------------------##
class reversalType():

    totalPreservation = "0"
    leftPreserving = "1"
    rightPreserving = "2"
    irreversible = "3"

## molecule
class molecule():

    def __init__(self,parent1_Index = -1 , parent2_Index = -1 , formation = "p" ):

        global moleculeCounter

        self.stability  =  np.random.random()*10  # [0-10]
        self.parent1_Index =  parent1_Index
        self.parent2_Index =  parent2_Index
        self.id         =  moleculeCounter
        self.formation  =  formation              # p = primal , s = separation , i = integration 

        self.stoichiometry = (1,1)

        self.code = []                            # values from 0 to 3 at each index

        # ------------------------------------- #
        #            Reversal Types             # 
        # ------------------------------------- #

        self.myReversalType = reversalType.irreversible 

        # right preserving = preserves parent_2, 
        # left preserving =  preserves parent_1 
        # #irreversible

        self.myReversalChilds = []  
                
        # reversal childs are child molecules that can convert back into the parent

        # reversal childs is an array of Indices to the GlobalMoleculeArray
        # a mol can have multiple reversalChilds, the limit is only dependent 
        # on  the number of child molecules a given molecule has.
        # reversal can only happen under interaction types

        # ------------------------------------- #
        #   Important for separation reaction   # 
        # ------------------------------------- #

        self.trueParent    = -1   
        self.enzymeParent  = -1    

        # ------------------------------------- #

        moleculeCounter   += 1

    def recomputInternalValues(mol):

        global globalMoleculeArray

        print(" > recompute mol :" + str(mol.id) + " / " + str(len(globalMoleculeArray)))

        # ----------------- set stoichiometry data for integration and separation products -------------------------- #

        if mol.formation != "p" :

            if mol.formation == "s":

                # the molecule with the highest stability is the one that has the value 1 in the soichiometry equation , aka , the "true parent" molecule

                if globalMoleculeArray[ mol.parent1_Index ].stability > globalMoleculeArray[mol.parent2_Index].stability :

                    mol.trueParent   = mol.parent1_Index
                    mol.enzymeParent = mol.parent2_Index

                    mol.stoichiometry = (1,int( 1 + np.round(np.random.random() * 4) ))

                else:

                    mol.enzymeParent = mol.parent1_Index
                    mol.trueParent   = mol.parent2_Index

                    mol.stoichiometry = (int(1 + round(np.random.random() * 4)),1)

            if mol.formation == "i":

                mol.stoichiometry = (int(1 + round(np.random.random() * 4) ),int( 1 + np.round(np.random.random() * 4))) 

        # ----------------- set codon data for primitive molecules --------------------------------------------------- #

        if mol.formation == "p" :

            for x in range(4):

                mol.code.append( round(np.random.random() * 3) )

            print("     (p) mol.code : " + str(mol.code))

        # ---------------- for non primitive molecules, the codon data is appended or sliced dynamicly --------------- #

        elif mol.formation == "i":

            print("     (i) prev mol.code parent 1 : " + str(globalMoleculeArray[mol.parent1_Index].code))
            print("     (i) prev mol.code parent 2 : " + str(globalMoleculeArray[mol.parent2_Index].code))

            mol.code = globalMoleculeArray[mol.parent1_Index].code + globalMoleculeArray[mol.parent2_Index].code 

            if len(mol.code) >= 16:

                print("     reconfig")

                array = mol.getLeastStablePositions()

                if len(array) == 0:
                    pass # this should be very rare , log this in the future

                elif len(array) == 1:

                    if array[0] < len(globalMoleculeArray[mol.parent1_Index].code) :

                        mol.code = mol.code[array[0]:]
                        mol.myReversalType = reversalType.rightPreserving
                        # low stability point is inside the leftPartent(parent_1), so only the right parent is preserved
                    else:

                        mol.code = mol.code[:array[0]]
                        mol.myReversalType = reversalType.leftPreserving
                        # low stability point is inside the rightPartent(parent_2), so only the left parent is preserved
                else:

                    #print(len(mol.code ))
                    #print(array[0])
                    #print(array[-1])
                    
                    mol.code = mol.code[array[0]:array[-1]]

                    mol.myReversalType = reversalType.irreversible

            else:

                mol.myReversalType = reversalType.totalPreservation     
                
            print("     (i) new mol.code : " + str(mol.code))

        elif mol.formation == "s":

            mol.code = []

            parentCode = globalMoleculeArray[ mol.trueParent ].code

            print("     (s) trueParent mol.code : " + str( parentCode ))

            if len(parentCode) <= 6 : # in case the parent code is too short to be split
                
                 for x in range(6):

                     mol.code.append( round(np.random.random() * 3) )

            else: # parent code is long enought to be split

                separationPoint =   len(parentCode) /  2 
                
                if np.random.random() < 0.5:
                    separationPoint = separationPoint * 1.5
                else:
                    separationPoint  = separationPoint * 0.5
                
                separationPoint = round(separationPoint)

                mol.code = parentCode[0:separationPoint]
            
            print("     (s) mol.code : " + str( mol.code ))  

            # separation operations are allways irreversible

            mol.myReversalType = reversalType.irreversible 

        else: # reversal 
            pass
        # ---------------------------- code based stability: where x = code[n] ------------------------------------- #
        
        #   0-1 -> -1   ,
        #   0-2 -> -0.5   ,
        #   0-3 -> -6   ,
        #   0-0 -> -0.2 ,   

        #   1-1 -> -2   ,
        #   1-2 -> -0.5   ,
        #   1-3 -> -4   ,

        #   2-2 -> -0.2 ,
        #   2-3 -> -4   ,   

        #   3-3 -> -12  ,

        prevCodon = mol.code[0]
        stabCount = 0
        for codon in range(1 , len(mol.code)):
            
            has0 = False
            has1 = False
            has2 = False
            has3 = False
            
            if prevCodon == 0 or codon == 0:
                has0 == True 
            if prevCodon == 1 or codon == 1:
                has1 == True
            if prevCodon == 2 or codon == 2:
                has2 == True
            if prevCodon == 3 or codon == 3:
                has3 == True
                
            if   has0 and has1 :
        
                stabCount += -1
            elif has0 and has2 :
             
                stabCount += -0.5
            elif has0 and has3 :
  
                stabCount += -6

            elif has1 and has2 :
          
                stabCount += -0.5
            elif has1 and has3 :
  
                stabCount += -4
            elif has2 and has3 :
       
                stabCount += -4
            
            elif has0:
 
                stabCount += -0.2
            elif has1:
               
                stabCount += -2
            elif has2:
           
                stabCount += -0.2
            elif has3:
               
                stabCount += -12

        mol.stability = stabCount  

    def getLeastStablePositions(self):

        print("===================== getLeastStablePositions =====================")

        posList = []

        # --------------------------------------------------- # 

        # code motifs and their respective stability values

        # code motif     stability        motif ID

        #   0-1 -----------> -1   ----------> 0
        #   0-2 -----------> -0.5 ----------> 1
        #   0-3 -----------> -6   ----------> 2
        #   0-0 -----------> -0.2 ----------> 3

        #   1-1 -----------> -2   ----------> 4
        #   1-2 -----------> -0.5 ----------> 5
        #   1-3 -----------> -4   ----------> 6

        #   2-2 -----------> -0.2 ----------> 7
        #   2-3 -----------> -4   ----------> 8

        #   3-3 -----------> -12  ----------> 9

        # --------------------------------------------------- #

        stabilityArray = []

        prevCodon = self.code[0]
        print("codin array : " + str(self.code))
        for codon in range(1 , len(self.code)):
            
            has0 = False
            has1 = False
            has2 = False
            has3 = False
            
            if prevCodon == 0 or codon == 0:
                has0 = True 
                #print("has0 = True ")
            if prevCodon == 1 or codon == 1:
                has1 = True
                #print("has1 = True ")
            if prevCodon == 2 or codon == 2:
                has2 = True
                #print("has2 = True ")
            if prevCodon == 3 or codon == 3:
                has3 = True
                #print("has3 = True ")

            if   has0 and has1 :
                stabilityArray.append(-1)
            elif has0 and has2 :
                stabilityArray.append(-0.5)
            elif has0 and has3 :
                stabilityArray.append(-6)  
            elif has1 and has2 :
                stabilityArray.append(-0.5) 
            elif has1 and has3 :
                stabilityArray.append(-4)   
            elif has2 and has3 :
                stabilityArray.append(-4)        
            elif has0:
                stabilityArray.append(-0.2)  
            elif has1:
                stabilityArray.append(-2)                
            elif has2:
                stabilityArray.append(-0.2)            
            elif has3:
                stabilityArray.append(-12)                
            else :
                pass


        lowestValue = 0
        count = 0

        print("stabilityArray : " + str(stabilityArray))

        for x in stabilityArray:
            if x < lowestValue:
                
                lowestValue = x
            count += 1

        print(lowestValue)
        
        for x in range(len(stabilityArray)):

            if stabilityArray[x] == lowestValue:
                posList.append(x)


        return posList

    def AddReversalChild(self,index):
        self.myReversalChilds.append(index)

## promoterGene
class promoterGene():

    def __init__(self, promoterCodeLenght):

        code = []
        global promoterGene_Count
        self.geneID = promoterGene_Count 

        promoterGene_Count += 1

        for x in range(promoterCodeLenght):
            code.append( round( np.random.random()*3 ) )

        self.promoterCode = code

    def matchToMolCode(self,molCode):

        self.promoterCode = []

        if len(molCode) > 6:

            excess = len(molCode) - 6
            start =  round( np.random.random()*excess ) 
            for x in range(start,len(molCode)):
                self.promoterCode.append(molCode[x])
                if len(self.promoterCode) == 6:
                    break
            return True
        elif len(molCode) == 6:

            for x in molCode:
                self.promoterCode.append(x)
                if len(self.promoterCode) == 6:
                    break
            return True
        else:

            for x in molCode:
                self.promoterCode.append(x)

            return False


    def mutate(self, mType = 0):

        if mType == 0:
            
            self.promoterCode[ round( np.random.random() * ( len(self.promoterCode)-1 ) ) ] = round(np.random.random()* 3)
        elif mType == 1 and len(self.promoterCode) <= 16:
            
            self.promoterCode.append(round(np.random.random()* 3))
        elif mType == 2 and len(self.promoterCode) >= 5 :

            if round(np.random.random()) == 0:

                self.promoterCode.pop(0)

            else:

                self.promoterCode.pop()  

## proteinCodingGene
class proteinCodingGene():

    def __init__(self, length):

        self.geneCode = []

        global proteinCodingGene_Count

        self.geneID = proteinCodingGene_Count

        proteinCodingGene_Count += 1

        for x in range(length):

            self.geneCode.append( round( np.random.random()*3 ) )

    def mutate(self,mType = 0):

        ## later add more complex mutations other than SNPs
        ## implement deletions and duplications

        if mType == 0:
            
            self.geneCode[ round( np.random.random()* ( len(self.geneCode)-1 ) ) ] = round(np.random.random()* 3)  



## organism
class organism():
    
    def __init__(self,promoterCount:int):

        print("startUp organism")

        ## ----------

        self.promoterCount = promoterCount

        self.promoterGenes = []   # class object, data for each promotor and its binding site
         
        self.codingGenes   = []   # class object, data for each gene and its binding site

        self.promoterToGeneMatches = [] # index n coresponds to promoter n, each promoter can have 1 to 4 genes, array of arrays [promoter][ gene_index,gene_index,gene_index...]

        geneIterator = 0

        ## ----------- set Autocrine Gene Domain - first promoter has an auto activation loop and 3 other molecule coding genes
        print("----------- set Autocrine Gene Domain")

        self.promoterToGeneMatches.append( [ int(geneIterator),int(geneIterator)+1,int(geneIterator)+2,int(geneIterator)+3 ] )
        geneIterator += 4

        ## ------------ set non basal genome

        print("------------ set non basal genome")

        for x in range(self.promoterCount - 1): # set number of genes per promoter 
            
            numberOfGenes = round(np.random.random()*3) + 1

            if numberOfGenes == 1:

                self.promoterToGeneMatches.append( [ int(geneIterator)] )

            elif numberOfGenes == 2:

                self.promoterToGeneMatches.append( [ int(geneIterator),int(geneIterator)+1 ] )

            elif numberOfGenes == 3:

                self.promoterToGeneMatches.append( [ int(geneIterator),int(geneIterator)+1,int(geneIterator)+2 ] )

            else:

                self.promoterToGeneMatches.append( [ int(geneIterator),int(geneIterator)+1,int(geneIterator)+2,int(geneIterator)+3 ] )

            geneIterator += numberOfGenes

        self.geneCount = geneIterator
         
        ## ------------ set the genes and promoter 

        print("------------ set the genes and promoter ")

        for x in range(self.geneCount):
            self.codingGenes.append(  proteinCodingGene( 6 + round( np.random.random() * 6 ) ) )
        
        for x in range(self.promoterCount ):
            self.promoterGenes.append( promoterGene( 6 ) )  
          
        ## ------------ check if first gene is an agonist of the first promoter,
        ## ------------ too activate the first basal autocrine cycle

        print("------------ check if the molecule produced by the first gene is an agonist of the first promoter ")
        count = 0
        for promoter in self.promoterGenes:

            geneIndex = self.promoterToGeneMatches[count][0]
            molID = geneticHashing(self.codingGenes [ geneIndex ].geneCode)
            validGeneCode = False

            while molID == None and validGeneCode == False:

                self.codingGenes[ geneIndex ] =  proteinCodingGene( 6 + round( np.random.random() * 6 ) )

                molID = geneticHashing( self.codingGenes[ self.promoterToGeneMatches[count][0] ].geneCode)

                
                if molID != None and len(globalMoleculeArray[molID].code ) >= 9:
                    validGeneCode = True
                    break

            promoter.matchToMolCode( globalMoleculeArray[molID].code )

            #print("-----Affinity-----")
            #print(promoterBindingAffinity(promoter.promoterCode,globalMoleculeArray[molID].code))

            count += 1
        
            if count >= 3:
                break


        #reCheck = True
        #count = 0

        #count2 = 0

        #while reCheck and count2 < 10: # if no match is found after 500 attempts then recompute the promoter code instead of the geneCode

        #    print(" ============================================================================================================ " + '\n')
                
        #    print(f" > recomput autocrine pathway, promoter, attempt : {count2} ")   
        #    count = 0
        #    while  reCheck and count < 200: # recompute the geneCode
        #        count+=1
        #        print(" ============================================================================================================ " + '\n')
                
        #        print(f" > recomput autocrine pathway, gene, attempt : {count} ")
            
        #        obj = geneticHashing( self.codingGenes[0].geneCode )
        #        #print( " > codingGene[0] hash molecule index output " + str(obj))
        #        while obj == None:

        #            self.codingGenes[0] =  proteinCodingGene( 6 + round( np.random.random() * 6 ) )
        #            obj = geneticHashing( self.codingGenes[0].geneCode )

        #        if obj != None:

        #            if promoterBindingAffinity( self.promoterGenes[0].promoterCode , globalMoleculeArray[    obj   ].code ) == 1 :
        #                reCheck = False
        #                print("Success")
        #            else:
        #                print(" Fail ")

        #        if reCheck == True:

        #            self.codingGenes[0] =  proteinCodingGene( 6 + round( np.random.random() * 6 ) ) 
        #            print("Recompute GeneCode NewCode : " + str(self.codingGenes[0].geneCode) )
            
        #    if reCheck == True:
        #        count2 += 1
        #        self.promoterGenes[0] = promoterGene(4)

        #if reCheck == False:
        #    print("------------------------------------------------------------------------------------" + '\n'+ '\n'+ '\n'  )
        #    print(f" >>> valid autocrine pathway computed , attempts : promoter {count2} , gene {count}")

        #else:

        #    raise ValueError("No Match Found")

        ## ======================================= Compute Molecules =======================================

        self.productMolecules_Index = []

        self.geneToMoleculeMatch = []    
        # len( geneToMoleculeMatch ) = len( codingGenes )
        # where [n] = x : n is the index to the coresponding gene in the codingGenes array 
        # where [n] = x : x is an Index to the globalMoleculeArray

        self.baseMoleculesStartingQuantities = []    

        self.moleculeQuantityArray = [] ## same index as simMolPool

        ## ------------- Compute Basal Molecules
        print(" ---------------- Compute Basal Molecules ---------------- ")
        for x in self.codingGenes:
            
            value = geneticHashing(x.geneCode)
            
            if value != None:
                self.geneToMoleculeMatch .append ( value )
                
        for x in range(len(self.geneToMoleculeMatch)):

            value =  np.random.random_integers( 200  ) 

            self.baseMoleculesStartingQuantities.append( value )
            self.moleculeQuantityArray.append(value)



        #print(self.geneCount)
        #print(self.geneToMoleculeMatch)
        #print(self.baseMoleculesStartingQuantities)

        ## ------------- Compute Derived Molecules

        print(" ---------------- Compute Derived Molecules ---------------- ")

        #  each value at preComputedInteractionsArray containts : 
        #  (class molecule parent 1 ,       <----- full object
        #   class molecule parent 2 ,       <----- full object
        #   St_1 ,                          <----- stoichiometry ratio 1
        #   St_2 ,                          <----- stoichiometry ratio 2
        #   list class molecule output [],  <----- Index to globalMolArray for each output
        #   refIndex_1 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   refIndex_2 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   refIndex_Output [] )            <----- Index to simMolPool for each Output , also an index to moleculeQuantityArray (they have matching indexes) 
        
        self.preComputedInteractionsArray = []  
       
        self.simMolPool = self.geneToMoleculeMatch.copy()   ## list of indexes to the globalMolArray
   
#       - x x x x x y y y 
#       # - x x x x y y y
#       # # - x x x y y y
#       # # # - x x y y y
#       # # # # - x y y y
#       # # # # # - y y y
#       # # # # # # - y y
#       # # # # # # # - y
#       # # # # # # # # - 

        startCol = 1

        tempSimMolPool = []

        molBindingLog = []

        recompute = True

        #print(" ----------------------------interactionMatrix------------------------------- ")
        #print(f"moleculeCounter : {moleculeCounter}")
        #global interactionMatrix
        #for x in interactionMatrix:
        #    print(x)

        #print(" ---------------------------------------------------------------------------- ")

        print("-------------")
        print("SimMolPool : ")
        print(self.simMolPool)
        print("-------------")

        c = 0
        while recompute and c < 50:
            c+=1
            recompute = False

            
            for row in range(0, len(self.simMolPool) - 1 ): 
           
               
                for col in range(startCol + row, len(self.simMolPool)):

                    if row < col:

                        st_1 , st_2 , mol , val =  evalInteraction(self.simMolPool[row],self.simMolPool[col])

                        #print("interaction " + str(val))
                        if val :

                            temp_id_array = []
                            refIndexOutput = []

                            molBindingLog.append([])
                            molBindingLog[-1] = f" || parents : {row} , {col} | outputs : "

                            for i in mol:
                            
                                alreadyExists = False

                                prevPos = -1
                                cnt = 0

                                for j in self.simMolPool:

                                    if i.id == j:
                                        alreadyExists = True
                                        prevPos = cnt
                                        print(i.id)
                                        print(self.simMolPool)
                                        print()
                                        break
                                    
                                    cnt += 1

                                cnt = 0

                                for k in tempSimMolPool:
                                    
                                    if i.id == k:
                                        alreadyExists = True
                                        print(i.id)
                                        print(tempSimMolPool)
                                        prevPos = cnt + len(self.simMolPool)
                                        print()
                                        break
                                    cnt += 1

                                if alreadyExists == False:

                                    refIndexOutput.append( len( self.moleculeQuantityArray) )
                            
                                    temp_id_array.append(i.id)

                                    tempSimMolPool.append(i.id) ## add new molecule
                            
                                    self.moleculeQuantityArray.append(0) ## add new molecule to mol Quantity array 

                                    molBindingLog[-1] += str ( str(i.id) + " " ) 

                                else :

                                    refIndexOutput.append( prevPos )
                                    temp_id_array.append(i.id)


                            self.preComputedInteractionsArray.append([
                                                                        globalMoleculeArray[self.simMolPool[row]] , #global
                                                                        globalMoleculeArray[self.simMolPool[col]] , #global
                                                                        st_1 , st_2 ,                                 
                                                                        temp_id_array ,   # global
                                                                        row , col ,       # local parent index
                                                                        refIndexOutput    # local output index
                                                                     ]) 
        
            if len(tempSimMolPool)>0:

                recompute = True
                startCol = len(self.simMolPool)
                self.simMolPool = self.simMolPool + tempSimMolPool.copy()

                print("-------------")
                print("tempMolPool : ")
                print(tempSimMolPool)
                print(molBindingLog)
                print("-------------")
                molBindingLog = []
                tempSimMolPool = []


        # ---- Promoter To Molecule

        # Important for the Transcription Phase
        self.promoterToMoleculeArray = []                                
        # array[x] = n   where x = promoter index @ self.promoterArray ; 
        # array[x] = n   where n = ( bool , [ Molecule index @ self.simMolPool ] )    
        
        # Important for the PreTranscription Phase 
        self.promoterToMolAffinityArray = []  
        # where affinity > 0.7  ( mol_Index (simMolPool) , promoter_Index , Affinity )

        for x in range(len(self.promoterGenes)) :

            for y in range(len(self.simMolPool)) :

                value = promoterBindingAffinity(self.promoterGenes[x].promoterCode , globalMoleculeArray[ self.simMolPool[y] ].code  )  
                
                if value > 0.7 : #    > 0.5 : smallest complete binding molecule size = 2 | > 0.67 : S C B M S  = 3 | > 0.75 : S C B M S  = 4 |  > 0.80 : S C B M S  = 5   

                    self.promoterToMolAffinityArray.append( ( y , x , value ) ) 

        for x in range( len( self.promoterGenes ) ):     # iterate promoter genes to set the Promoter To Molecule Array
            
            moleculeIndexList = []
            hasCodingMolecule = False
            for y in self.promoterToGeneMatches[x]:      # iterate each gene that each promoter has
                     
                     res =  geneticHashing( self.codingGenes[y].geneCode )    # compute the M molecule that is created by each gene
                     
                     if res != None:
                         
                         for z in range( len(self.simMolPool) ):     # iterate simMolPool to find which index @ simMolPool coresponds to the M molecule 
                             if res == self.simMolPool[z]:
                                  moleculeIndexList.append(z)    
                                  hasCodingMolecule == True
                                  break

                     else :
                         moleculeIndexList.append(-1) # faulty gene that doesnt code for anything  


            if  hasCodingMolecule == False:

                self.promoterToMoleculeArray.append([False,moleculeIndexList])

                print(" promoter " + str(x) + " has no valid molecule coding Genes")
            else:

                self.promoterToMoleculeArray.append([True,moleculeIndexList])

                print(" promoter " + str(x) + " has " + str(len(moleculeIndexList)) +  " valid molecule coding Genes")
         
        outputOrganismDataToExcel( self )

        # ---- Sim Data vars
        print()

        # mol Quantity Array is declared before
        self.moleculeDecayArray  = [] ## same index as simMolPool , only used for display reasons and during iteration cycle
        self.lastMolDecayArray = None        
        self.avgMolDecayArray = None
        
        self.lastMolQntArray = None
        self.avgMolQntArray = None



        for x in self.moleculeQuantityArray:

            self.lastMolQntArray.append(0)
            self.avgMolQntArray.append(0)

            self.lastMolDecayArray.append(0)
            self.avgMolDecayArray.append(0)
            self.moleculeDecayArray.append(0)

        self.iterationCount = 0

        self.geneExpressionArray = [] ## each value at [n] is an array [int] of the coresonding genes, and the activation value 
        # of said genes and the promoter, where [n][0] is the activation value of the promoter and [n][1-m] is the gene transcrtiption

        self.lastgeneExpressionArray = None
        self.avgGeneExpressionArray = None

        for x in range(self.promoterToGeneMatches):

            self.geneExpressionArray.append([])
            self.geneExpressionArray[-1].append(1)

            for y in range(x):
                self.geneExpressionArray[-1].append(-1)  
                # this is because geneExpressionArray has the following format : example : [1(promoter_0),-1(gene_0),-1,-1,1(promoter_1),-1(gene_3),-1,-1,-1,1,-1,1,-1,-1,1(...)]
        
        for x in self.geneExpressionArray:
            self.avgGeneExpressionArray  .append([])
            self.lastGeneExpressionArray .append([])

        ##   ---- ABYSMAL DOGSHIT CODE ----   ##
        ##   ---- WHEN ENOUGH TIME HAS PASSED, ONLY GOD WILL KNOW WHAT THIS CODE DOES, OR HOW IT WORKS ----   ##
        #         COMPUTE MOLECULE CYCLES / AUTO CATALYTIC NETWORKS OF ORDER 1-4  ##
        # look at page5 of GeneSim.drawio 

        def compareEquations(eq1, eq2):
            
            for x in self.preComputedInteractionsArray[eq2][7] :
            
                if self.preComputedInteractionsArray[eq1][5] == x or self.preComputedInteractionsArray[eq1][6] == x :
            
                    return True
            for x in self.preComputedInteractionsArray[eq1][7] :
            
                if self.preComputedInteractionsArray[eq2][5] == x or self.preComputedInteractionsArray[eq2][6] == x :
            
                    return True

            return False

        def readInteractionsArray( searchType : str , molIndex : int): # search type ( parent,  output)
            retVal = [False,-1,-1] # search result, equation Index , parent/output Index ] 

            exitLoop = False

            eq_count = 0
            sub_count = 0

            for x in self.preComputedInteractionsArray:
                 if searchType == "parent" :                   # search in parent

                     if x[5] == molIndex:
                         retVal[0] = True
                         retVal[1] = eq_count     # equation index
                         retVal[2] = 0            # parent 1 
                         break
                     elif  x[6] == molIndex:
                         retVal[0] = True
                         retVal[1] = eq_count     # equation index
                         retVal[2] = 1            # parent 2
                         break

                 elif searchType == "output" :                           # search in output
                    sub_count = 0
                    for i in x[7]:
                        if i == molIndex:
                            retVal[0] = True
                            retVal[1] = eq_count  # equation index
                            retVal[2] = sub_count # output index
                            exitLoop = True
                            break
                        sub_count += 1

                 if exitLoop:
                        break

                 eq_count +=1
                
            return retVal
        
        def findPrecursorEquations(equationIndexArray, targetMolecule):   # this function finds precursor equations to the supplied equationIndexArray, AND it also returns an array with equations that contain the target molecule as a REAGENT/ Parent
            
            returnArray = []              # (parent_eq_Index,eq_Index,1) parent_1 is a output
                                          # (parent_eq_Index,eq_Index,2) parent_2 is a output

                                          # (parent_eq_Index,eq_Index,3) parent_1 is a output AND target reagent is a parent_1
                                          # (parent_eq_Index,eq_Index,4) parent_1 is a output AND target reagent is a parent_2
                                          
                                          # (parent_eq_Index,eq_Index,5) parent_2 is a output AND target reagent is a parent_1
                                          # (parent_eq_Index,eq_Index,6) parent_2 is a output AND target reagent is a parent_2

            xCount = 0

            for compEQ in equationIndexArray:
                
                for equation in self.preComputedInteractionsArray: 
                    
                    for output in x[7]:
                        
                        if self.preComputedInteractionsArray[compEQ][5] == output:
                            
                            if equation[5] == targetMolecule:        # parent_1 is a output AND target reagent is a parent_1
                                returnArray.append((compEQ,xCount,3))
                            elif equation[6] == targetMolecule:      # parent_1 is a output AND target reagent is a parent_2
                                returnArray.append((compEQ,xCount,4))
                            else:                             # parent_1 is a output
                                returnArray.append((compEQ,xCount,1))

                        elif self.preComputedInteractionsArray[compEQ][6] == output:
                            
                            if equation[5] == targetMolecule:        # parent_2 is a output AND target reagent is a parent_1
                                returnArray.append((compEQ,xCount,5))
                            elif equation[6] == targetMolecule:      # parent_2 is a output AND target reagent is a parent_2
                                returnArray.append((compEQ,xCount,6))
                            else:                             # parent_2 is a output
                                returnArray.append((compEQ,xCount,2))
                    
                    xCount += 1

            return returnArray # findPrecursorEquations(equationIndexArray, targetMolecule):
        
        count = 0
        
        self.cyclicPathways = []

        for x in range(len(self.preComputedInteractionsArray)):
            
            print("Searching Equation " + str(count) + "")

            validadtedPaths = [] # [path order,eq_index,eq_index,eq_index,eq_index,...]

            possiblePaths = []   # [path order,eq_index,eq_index,eq_index,eq_index,...]

            mainMol_1 = x[7][0]

            #cycle 1

            precursorEquations = findPrecursorEquations( [x], mainMol_1 )

            param_eq = []

            for equation in precursorEquations:

                # parent N is an output and Target reagent is a parent
                if equation [2] == 3 or equation [2] == 4 or equation [2] == 5 or equation [2] == 6:

                    param_eq.append(equation[1])

                    possiblePaths.append( [ 1, equation[0] , equation[1] ] )   # [ 1 , parent equation index, equation index ]

                # parent is an output
                elif equation[2] == 1 or equation[2] == 2:   

                    validadtedPaths.append( [1 , equation[0], equation[1] ] )  # [ 1 , parent equation index, equation index ]

            order = 1

            hasOpenPaths = True

            while(hasOpenPaths and order < 3):

                precursorEquations = findPrecursorEquations( param_eq, mainMol_1 )
                 
                if len(precursorEquations) == 0:

                    hasOpenPaths = False

                param_eq.clear()

                for equation in precursorEquations:

                    if equation [2] == 3 or equation [2] == 4 or equation [2] == 5 or equation [2] == 6:

                        cnt = 0

                        branchFound = False

                        for x in possiblePaths:
                            #check the order

                            if x[-1] == equation[0]:
                                if x[0] == order:

                                    possiblePaths[cnt][0] += 1
                                    possiblePaths[cnt].append(equation[1])
                                    branchFound=True
                                    break

                            cnt+=1

                        if branchFound == False: ## find a matchin path that already exists and duplicate it to create a branch
                             for x in possiblePaths:
                           
                                 if x[-1] == equation[0]:
                                     possiblePaths.append(x)
                                     possiblePaths[-1][-1] = equation[1] # replace the old end value with a diff vale(the branching value)

                        param_eq.append(equation[1])

                    elif equation [2] == 1 or equation [2] == 2:
                         for x in possiblePaths:
                             if x[-1] == equation[0]:
                                 validadtedPaths.append(x)
                                 validadtedPaths[-1].append(equation[1])
                                 validadtedPaths[-1][0] += 1

                order += 1

            count += 1

            # compute validadted paths

            for t in possiblePaths:
                if compareEquations(t[1], t[-1]):
                    validadtedPaths.append(t)

            for t in validadtedPaths:
                self.cyclicPathways.append(t)

            print()

    ## ============== RUN SIMULATION ================ ##

    def runSim(self,iterations : int): 

        i = 0

        for x in range(len(self.moleculeQuantityArray)):
            self.lastMolQntArray   [x] = self.moleculeQuantityArray[x]
            self.lastMolDecayArray [x] = self.moleculeDecayArray[x]

        for x in self.geneExpressionArray:
            self.lastGeneExpressionArray .append(x)

        while( i < iterations ):
           
             # compute promoter gene activation
                       # ( mol_Index (simMolPool) , promoter_Index , Affinity )
           for x in self.promoterToMolAffinityArray:                                # iterate through all promoter-molecule combination pairs that have an affinity > 0.7

                   qnt = self.moleculeQuantityArray[ x[0] ] 

                   if qnt > 0:                                                      # agonist x[0] to the receptor x[1] has a concentration > in the organism 
                       
                       self.geneExpressionArray[x][0] = round( qnt * x[2] )

                       if self.promoterToMoleculeArray[ x[1] ][0] != False:

                           for y in range(1,self.promoterToMoleculeArray[ x[1] ]) :    
                                if y != -1:                                                  # read and iterate the promoter to molecule array at the promoter index x[1]
                                   self.moleculeQuantityArray[ y ] += round( qnt * x[2] )    # transcribe asssociated molecules by round(quantity * affinity)
                                   self.geneExpressionArray[x][0] = round( qnt * x[2] )
                                else:
                                   self.geneExpressionArray[x][0] = round( qnt * x[2] )

           # compute molecule reactions

           for x in self.preComputedInteractionsArray:
              
              totalQnt = sum(self.molQuantityArray)

              st_1 = x[ 2 ] # stoichiometry of parent 1 
              st_2 = x[ 3 ] # stoichiometry of parent 2 

              abs_1 = self.molQuantityArray[ x[ 5 ] ]  # absolute value
              abs_2 = self.molQuantityArray[ x[ 6 ] ]  # absolute value

              rel_1 = abs_1/totalQnt
              rel_2 = abs_2/totalQnt

              interactionCount = rel_1 * rel_2

              delta1 = totalQnt * interactionCount * st_1
              delta2 = totalQnt * interactionCount * st_2

              delta_out = totalQnt * interactionCount
              
              self.molQuantityArray[ x[5] ] -= delta1
              self.molQuantityArray[ x[6] ] -= delta2

              output_RefIndex = x[7] 

              for x in output_RefIndex :
                  self.molQuantityArray[ x ] += delta_out
              

           # compute molecule halflives
            
           for x in range(len(self.molQuantityArray)):
               
               stab = globalMoleculeArray[ self.simMolPool[x] ].stability

               amountDecay = self.molQuantityArray[x] + round( self.molQuantityArray[x] * (stab / 100) )

               if amountDecay > self.molQuantityArray[x]:
                   self.moleculeDecayArray[x] = self.molQuantityArray[x]
                   self.molQuantityArray[x] = 0
               else :
                   self.moleculeDecayArray[x] = amountDecay
                   self.molQuantityArray[x] -= amountDecay

           i+= 1  #organism

        self.iterationCount += 1
        
        return  self.moleculeQuantityArray, self.moleculeDecayArray , self.geneExpressionArray, self.lastMolQntArray , self.lastMolDecayArray , self.lastGeneExpressionArray  
  
    ## ============= COMPUTE METABOLISM =============== ##
  
    def computeMetabolicPathways(equationArray):
       
        #  each value at preComputedInteractionsArray containts : 
        #  (0 class molecule parent 1 ,       <----- full object
        #   1 class molecule parent 2 ,       <----- full object
        #   2 St_1 ,                          <----- stoichiometry ratio 1
        #   3 St_2 ,                          <----- stoichiometry ratio 2
        #   4 list class molecule output [],  <----- Index to globalMolArray for each output
        #   5 refIndex_1 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   6 refIndex_2 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   7 refIndex_Output [] )            <----- Index to simMolPool for each Output , also an index to moleculeQuantityArray (they have matching indexes) 
        
        equationInteractionMatrix = [] # int type matrix of n x n where n = equationArray.len
        equationInteractionBoolArray = [] # log all the equations that are already computed
        
        for equation_x in equationArray:
            equationInteractionMatrix.append([])
            equationInteractionBoolArray.append(False)
            for equation_y in equationArray:
                equationInteractionMatrix[-1].append(-1)

        x = 0
        y = 0

        for equation_x in equationArray:
            for equation_y in equationArray:
                if x != y: # no point in checking against the same equation

                    input_1 = equation_x[5]
                    input_2 = equation_x[6]
              
                    #for each of the inputs in eq_x check if the outputs in eq_y match, GenSim.drawio page 5
                    for output in equation_y[7]:
                        if output == input_1 or output == input_2:
                            equationInteractionMatrix[x][y] == y
                y+=1
            x+=1

        # part where we do the needfull and compute the metabolic pathways

        for i in range(len(equationInteractionMatrix),0,-1):
            
            containsEq = False

            for path in metabolicPathways :

                if containsEq == True:
                    break

                for value in path:
                    if value == i:
                        containsEq = True
                        break


            if containsEq == False:

                metabolicPathways = [] # array of arrays , no specific shape

                for eq1 in range(len(equationInteractionMatrix),0,-1):
            
                        branches = 0
                        for eq2 in equationInteractionMatrix[eq1] :
                             if eq2 != -1:
                                 branches += 1
                
                        for path in metabolicPathways:
                            if path[-1] == eq1:
                                for y in range(branches-1):
                                    metabolicPathways.append(x)

                        for eq2 in equationInteractionMatrix[eq1] :

                            if eq2 != -1 :

                                for path in metabolicPathways:

                                    if eq1 == path[-1]:

                                        path[-1].append(eq2)




    ## ============= GET ORGANISM DATA =============== ##

    def getOrganismData(self):
        
        #  metaData , molCountData , array_4loop , array_3loop , array_2loop , data_splicing , data_binding
        
        #  metaData       : ( organism ID (int) - Generation (int) - Branch (str) )
        #  molCountData   : ( simPoolCount (int) , BaseMols (int) , Order1Mols (int) , Order2Mols (int) , Order3Mols (int) , Order4Mols (int) 
        #                     codedBaseMols (int) , codedOrder1Mols (int) , codedOrder2Mols (int) , codedOrder3Mols (int) , codedOrder4Mols (int) ) 
        #  array_4loop    : ( 
        #                     ( molID_A  , molID_B  , molID_C  , molID_D  ) , [int]
        #                     ( molID_Na , molID_Nb , molID_Nc , molID_Nd ) , [int]
        #                     ( prm_A    , prm_B    , prm_C    , prm_D    ) , [str]
        #                     ( gene_A   , gene_B   , gene_C   , gene_D   )   [str] 
        #                   ) 
        #  array_3loop    : ( 
        #                     ( molID_A  , molID_B  , molID_C  ) , [int]
        #                     ( molID_Na , molID_Nb , molID_Nc ) , [int]
        #                     ( prm_A    , prm_B    , prm_C    ) , [str]
        #                     ( gene_A   , gene_B   , gene_C   )   [str] 
        #                   ) 
        #  array_2loop    : ( 
        #                     ( molID_A  , molID_B  ) , [int]
        #                     ( molID_Na , molID_Nb ) , [int]
        #                     ( prm_A    , prm_B    ) , [str]
        #                     ( gene_A   , gene_B   )   [str] 
        #                   ) 
        #  data_splicing  : int
        #  data_binding   : int

        metaData = " ID : test | Generation : 0 | Branch : str "
        
        molCountData = ( len(self.simMolPool) , len(self.geneToMoleculeMatch) , "?" , "?" , "?" , "?" , "?" , "?" ,"?" ,"?" ,"?" )
        
        array_4loop = []
        array_3loop = []
        array_2loop = []
        
        for path in self.cyclicPathways :

            if path[0] == 2:

                array_2loop.append(  [] , [] , [] , [] , [] , [] )

                lastMol0 = self.preComputedInteractionsArray[path[1]][5]
                lastMol1 = self.preComputedInteractionsArray[path[1]][6]

                for i in self.preComputedInteractionsArray[ path[2] ] [7]: # compare last mol to the outputs of the equation

                    if lastMol0 == i:
                            
                        array_2loop[0].append(lastMol0) # the main molecule slot, so mol0 is the main reagent

                        array_2loop[1].append(lastMol1) # the cofactor molecule slot, mol1 is the cofactor

                        geneIndex_main = self.getGeneByMolID( lastMol0 )
                        geneIndex_coenzyme = self.getGeneByMolID( lastMol1 )
                        
                        array_2loop[3].append( geneIndex_main ) # set gene_Main
                        array_2loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                        array_2loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                        array_2loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        break

                    elif lastMol1 == i:
                                
                        array_2loop[0].append(lastMol1) # the main molecule slot, so mol1 is the main reagent

                        array_2loop[1].append(lastMol0) # the cofactor molecule slot, mol0 is the cofactor

                        geneIndex_main = self.getGeneByMolID( lastMol1 )
                        geneIndex_coenzyme = self.getGeneByMolID( lastMol0 )
                        
                        array_2loop[3].append( geneIndex_main ) # set gene_Main
                        array_2loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                        array_2loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                        array_2loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )
                        break

                lastMol0 = self.preComputedInteractionsArray[path[2]][5]
                lastMol1 = self.preComputedInteractionsArray[path[2]][6]

                for i in self.preComputedInteractionsArray[path[1]][7]: # compare last mol to the outputs of the equation

                     if lastMol0 == i:
                            
                        array_2loop[0].append(lastMol0) # the main molecule slot, so mol0 is the main reagent

                        array_2loop[1].append(lastMol1) # the cofactor molecule slot, mol1 is the cofactor

                        geneIndex_main = self.getGeneByMolID( lastMol0 )
                        geneIndex_coenzyme = self.getGeneByMolID( lastMol1 )
                        
                        array_2loop[3].append( geneIndex_main ) # set gene_Main
                        array_2loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                        array_2loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                        array_2loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        break

                     elif lastMol1 == i:
                                
                        array_2loop[0].append(lastMol1) # the main molecule slot, so mol1 is the main reagent

                        array_2loop[1].append(lastMol0) # the cofactor molecule slot, mol0 is the cofactor

                        geneIndex_main = self.getGeneByMolID( lastMol1 )
                        geneIndex_coenzyme = self.getGeneByMolID( lastMol0 )
                        
                        array_2loop[3].append( geneIndex_main ) # set gene_Main
                        array_2loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                        array_2loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                        array_2loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )
                        break

             

            elif path[0] == 3:

                array_3loop.append( [] , [] , [] , [] , [] , []) # molID [] , molID_Cofactor [] , prm [] , gene [] 

                lastMol0 = self.preComputedInteractionsArray[path[-1]] [5]
                lastMol1 = self.preComputedInteractionsArray[path[-1]] [6]

                for j in range(1,len(path)):

                    for i in self.preComputedInteractionsArray[path[j]][7]: # compare last mol to the outputs of the equation

                        if   lastMol0 == i:
                            array_3loop[0].append(lastMol0)
                            array_3loop[1].append(lastMol1)

                            geneIndex_main = self.getGeneByMolID( lastMol0 )
                            geneIndex_coenzyme = self.getGeneByMolID( lastMol1 )

                            array_3loop[3].append( geneIndex_main ) # set gene_Main
                            array_3loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                            array_3loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                            array_3loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        elif lastMol1 == i:

                            array_3loop[0].append(lastMol1)
                            array_3loop[1].append(lastMol0)

                            geneIndex_main = self.getGeneByMolID( lastMol1 )
                            geneIndex_coenzyme = self.getGeneByMolID( lastMol0 )

                            array_3loop[3].append( geneIndex_main ) # set gene_Main
                            array_3loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                            array_3loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                            array_3loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        lastMol0 = self.preComputedInteractionsArray[ path[i] ] [5]
                        lastMol1 = self.preComputedInteractionsArray[ path[i] ] [6]



            elif path[0] == 4:

                array_4loop.append(  [] , [] , [] , [] , [] , []  ) # molID [] , molID_Cofactor [] , prm_main [] , gene_main [] , prm_coenzyme [] , gene_coenzyme []


                lastMol0 = self.preComputedInteractionsArray[path[-1]] [5]
                lastMol1 = self.preComputedInteractionsArray[path[-1]] [6]

                for j in range(1,len(path)):

                    for i in self.preComputedInteractionsArray[path[j]][7]: # compare last mol to the outputs of the equation

                        if   lastMol0 == i:
                            array_4loop[0].append(lastMol0)
                            array_4loop[1].append(lastMol1)

                            geneIndex_main = self.getGeneByMolID( lastMol0 )
                            geneIndex_coenzyme = self.getGeneByMolID( lastMol1 )

                            array_4loop[3].append( geneIndex_main ) # set gene_Main
                            array_4loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                            array_4loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                            array_4loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        elif lastMol1 == i:

                            array_4loop[0].append(lastMol1)
                            array_4loop[1].append(lastMol0)

                            geneIndex_main = self.getGeneByMolID( lastMol1 )
                            geneIndex_coenzyme = self.getGeneByMolID( lastMol0 )

                            array_4loop[3].append( geneIndex_main ) # set gene_Main
                            array_4loop[5].append( geneIndex_coenzyme ) # set gene_coenzyme

                            array_4loop[2].append( self.getPromotorByGeneID( geneIndex_main ) )
                            array_4loop[4].append( self.getPromotorByGeneID( geneIndex_coenzyme ) )

                        lastMol0 = self.preComputedInteractionsArray[ path[i] ] [5]
                        lastMol1 = self.preComputedInteractionsArray[ path[i] ] [6]


        return metaData,molCountData,array_4loop,array_3loop,array_2loop,0,0  ## organism

    def getGeneByMolID(self,molIndex):

        retVal = -1

        for i in self.geneToMoleculeMatch:
            if i == self.simMolPoolmolID[molIndex]:
                retVal = i
                break

        return retVal
         
    def getPromotorByGeneID(self,geneIndex):
        
        count = 0
        retVal = -1
        
        for i in self.promoterToGeneMatches:

            if geneIndex in i:
                
                retVal = count

                break
            count +=1

        return retVal  
      

## externalEnvironment
class externalEnvironment():

    def __init__(self , moleculeIndexArray : list[int] , moleculeCount = 0  ):
        self.moleculeIndexArray
        self.moleculeCount

        if moleculeCount == 0:   ## set current env molecules to the predefined molecule array

            self.moleculeIndexArray = moleculeIndexArray

        else:                    ## generate a random selection of environment molecules
            
            for x in range(moleculeCount):
                
                self.moleculeIndexArray.append( round(np.random.random()* (len(globalMoleculeArray) -1) ) )

    def changeRandomEnvMol(self):

        position = round( np.random.random() * ( len(self.moleculeIndexArray)-1 ) ) 

        self.moleculeIndexArray[position] = round( np.random.random() * ( len ( self.moleculeIndexArray ) - 1 ) )  

##---------------- Sim Env ------------------##

activeOrganism = None
# startup sim env
def startUpSimEnv( loadEnvID = -1  , saveEnvID = -1 , loadOrganismID = -1 , saveOrganismID = -1):

    if loadEnvID >= 0:
        print(f"loading Env data from save ID : {loadEnvID}...")
        loadEnvData(loadEnvID)
        print("data loaded")
    else:
        print("Generating Env data from scratch...")
        genBaseMoleculeArrays()
        computeInteractionMatrix()
        computeMoleculeReversal()
        if saveEnvID >= 0:
            saveEnvData(saveEnvID)
            print(f"saving Env data to ID : {saveEnvID}...")

    print()
    print(moleculeCounter)
    print()
    #outputDataToExcel(excelDataType.interaction_matrix)
    print("reversalCounter " + str(reversalCounter))
    print()
    global activeOrganism 
    activeOrganism = organism(20)

def runSimEnv( ):
    
   molDataMatrix,genePromoterActivationArray,moleculeQntArray = activeOrganism.runSim(1)

dataStorage_Adress = "C:/Users/bruklaner/Desktop/PyGene/PyGeneCode/moleculePresets"

# ---------------------------------- LOAD SAVE ---------------------------------------- #

# Save Env Data
def saveEnvData(id):

    global baseMoleculeArray
    global derivedMoleculesArray
    global moleculeReactionMatrix
    global globalMoleculeArray
    global interactionMatrix

    global moleculeCounter
    global moleculeCountLog

    file_path_1 = dataStorage_Adress + f"/envSave_{id}_baseMoleculeArray"
    file_path_2 = dataStorage_Adress + f"/envSave_{id}_derivedMoleculesArray"
    file_path_3 = dataStorage_Adress + f"/envSave_{id}_moleculeReactionMatrix"
    file_path_4 = dataStorage_Adress + f"/envSave_{id}_globalMoleculeArray"
    file_path_5 = dataStorage_Adress + f"/envSave_{id}_interactionMatrix"

    file_path_6 = dataStorage_Adress + f"\envSave_{id}_moleculeCounter"
    file_path_7 = dataStorage_Adress + f"\envSave_{id}_moleculeCountLog"

    with open(file_path_1, "wb") as file:
        pickle.dump(baseMoleculeArray, file)

    with open(file_path_2, "wb") as file:
        pickle.dump(derivedMoleculesArray, file)

    with open(file_path_3, "wb") as file:
        pickle.dump(moleculeReactionMatrix, file)

    with open(file_path_4, "wb") as file:
        pickle.dump(globalMoleculeArray, file)

    with open(file_path_5, "wb") as file:
        pickle.dump(interactionMatrix, file)

    with open(file_path_6, "wb") as file:
        pickle.dump(moleculeCounter, file)

    with open(file_path_7, "wb") as file:
        pickle.dump(moleculeCountLog, file)

# Load Env Data
def loadEnvData(id):

    global baseMoleculeArray
    global derivedMoleculesArray
    global moleculeReactionMatrix
    global globalMoleculeArray
    global interactionMatrix

    global moleculeCounter
    global moleculeCountLog

    file_path_1 = dataStorage_Adress + f"\envSave_{id}_baseMoleculeArray"
    file_path_2 = dataStorage_Adress + f"\envSave_{id}_derivedMoleculesArray"
    file_path_3 = dataStorage_Adress + f"\envSave_{id}_moleculeReactionMatrix"
    file_path_4 = dataStorage_Adress + f"\envSave_{id}_globalMoleculeArray"
    file_path_5 = dataStorage_Adress + f"\envSave_{id}_interactionMatrix"

    file_path_6 = dataStorage_Adress + f"\envSave_{id}_moleculeCounter"
    file_path_7 = dataStorage_Adress + f"\envSave_{id}_moleculeCountLog"


    with open(file_path_1, "rb") as file:
        baseMoleculeArray = pickle.load(file)
    with open(file_path_2, "rb") as file:
        derivedMoleculesArray = pickle.load(file)
    with open(file_path_3, "rb") as file:
        moleculeReactionMatrix = pickle.load(file)
    with open(file_path_4, "rb") as file:
        globalMoleculeArray = pickle.load(file)
    with open(file_path_5, "rb") as file:
        interactionMatrix = pickle.load(file)
    with open(file_path_6, "rb") as file:
        moleculeCounter = pickle.load(file)
    with open(file_path_7, "rb") as file:
        moleculeCountLog = pickle.load(file)

# ---------------------------------------------------- #
#                     EXCEL HANDLER                    #
# ---------------------------------------------------- #

# excelDataType
class excelDataType():
    
    A = ""
    interaction_matrix_data_analysis = "IM_DA"
    interaction_matrix = "IM"

    optn = A

# outputDataToExcel
def outputDataToExcel( dataType : excelDataType.optn):
    
    global interactionMatrix

    if dataType == excelDataType.interaction_matrix:

        wb = opx.load_workbook( os.getcwd() + "/DataView.xlsx" ) 

        sheet = wb["Interaction Matrix"]
    
        sheet.delete_rows(1,1500)
    
        # interactionMatrix : symetrical matrix, pair wise interactions ( id [] , stoichiometry_1 , stoichiometry_2,  )

        for row in interactionMatrix:
            filterData = []
            for cell in row:
                if cell == None:
                    filterData.append("")
                else:
                    a = str( cell[0] )
                    b = str( cell[1] )
                    c = str( cell[2] )
                    d = a + " | " + b + " | " + c
                    filterData.append( d )  

            sheet.append(filterData)
            
        wb.save( os.getcwd() + "/DataView.xlsx" )
        wb.close()
    
    elif dataType == excelDataType.interaction_matrix_data_analysis:

        wb = opx.load_workbook( os.getcwd() + "/DataView.xlsx" ) 

        sheet = wb["Interaction Matrix Analysis"]

        sheet.delete_rows(1,1500)

        # interactionMatrix : symetrical matrix, pair wise interactions ( id [] , stoichiometry_1 , stoichiometry_2,  )


        for row in interactionMatrix:
       
            filterData = []
            filterData.append(0)

            for cell in row:

                if cell != None:

                    filterData[-1] += 1
                    

            sheet.append(filterData)
            
        wb.save( os.getcwd() + "/DataView.xlsx" )
        wb.close()
 
# outputOrganismDataToExcel      
def outputOrganismDataToExcel( organism_ : organism):

        promToMolArray = organism_.promoterToMoleculeArray
        promToMolAffinity = organism_.promoterToMolAffinityArray
        geneToMol = organism_.geneToMoleculeMatch
        simMolPool = organism_.simMolPool
        preCompArray = organism_.preComputedInteractionsArray

        wb = opx.load_workbook( os.getcwd() + "/DataView.xlsx" ) 

        sheet = wb["Precomputed Interaction Matrix"]
        sheet2 = wb["Internal Organism Data"]

        sheet.delete_rows(1,1500)
        sheet2.delete_rows(1,1500)

                #  each value at preComputedInteractionsArray containts : 
        #  (class molecule parent 1 ,       <----- full object
        #   class molecule parent 2 ,       <----- full object
        #   St_1 ,                          <----- stoichiometry ratio 1
        #   St_2 ,                          <----- stoichiometry ratio 2
        #   list class molecule output [],  <----- Index to global molecule array for each output mol
        #   refIndex_1 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   refIndex_2 ,                    <----- Index to simMolPool for each parent molecule , also an index to moleculeQuantityArray (they have matching indexes) 
        #   refIndex_Output [] )            <----- Index to simMolPool for each Output , also an index to moleculeQuantityArray (they have matching indexes) 
        
        ## --------------------------------------------------------------- ## Pre Computed Interactions Array

        sheet2.append(["Pre Computed Interactions Array"])

        filterData = []
        filterData1 = []
        filterData2 = []
        filterData3 = []
        filterData4 = []
        filterData5 = []


        count = 0
        for x in preCompArray:

            filterData.append (f" sim parent : { x[5] }")
            filterData1.append(f" sim parent : { x[6] }")
            temp = []


            for y in x[7]:
                temp.append(y)
            filterData2.append( " sim output : " + str(temp))


            filterData3.append (f" global parent : { x[0].id }")
            filterData4.append(f" global parent : { x[1].id}")
            temp = []


            for y in x[4]:
                temp.append(y)
            filterData5.append( " global output : " + str(temp))

            count+=1

        sheet2.append(filterData)
        sheet2.append(filterData1)
        sheet2.append(filterData2)
        sheet2.append(filterData3)
        sheet2.append(filterData4)
        sheet2.append(filterData5)

        sheet2.append([""])

        ## --------------------------------------------------------------- ## Simulated Molecule Pool

        sheet2.append(["Organism Molecule Pool"])

        filterData = []

        count = 0
        for x in simMolPool:
            filterData.append(f" local Mol {count} : global Mol {x}")
            count+=1
        sheet2.append(filterData)
        sheet2.append([""])
        ## --------------------------------------------------------------- ## Gene To Molecule

        sheet2.append(["Gene To Molecule"])

        filterData = []

        count = 0
        for x in geneToMol:
            filterData.append(f" gene {count} : mol {x}")
            count+=1
        sheet2.append(filterData)

        ## --------------------------------------------------------------- ## Promoter To Gene Array

        # promoterToMolArray[x] : (bool,array[int])
        sheet.append(["Promoter Index " , " Gene Index ", " Gene Index ", " Gene Index ", " Gene Index " ])
        promoterCount = 0
        
        for slot in promToMolArray:
            filterData = []
            filterData.append( "P" + str(promoterCount) )
            for gene in slot[1]:

                 if gene == -1:

                    filterData.append( "---" )
                 else :
                    filterData.append( "G " + str(gene) )
            promoterCount += 1
            sheet.append(filterData)
        sheet.append([""])
        ## -------------------------------------------------------------- ## Promoter To Molecule Affinity

        sheet.append(["mol_Index(simMolPool)" , "promoter_Index" , "Affinity" ])
        # where affinity > 0.7  ( mol_Index (simMolPool) , promoter_Index , Affinity )
        print(promToMolAffinity)
        lastMolIndex = promToMolAffinity[0][1]
        rowData = []
        for x in promToMolAffinity:
            
            if lastMolIndex == x[1]:
                rowData.append( str( x[0] ) )
                rowData.append( str( x[1] ) )
                rowData.append( str( x[2] ) )
            else :
                sheet.append(rowData)
                rowData = []
                lastMolIndex = x[1]
                rowData.append( str( x[0] ) )
                rowData.append( str( x[1] ) )
                rowData.append( str( x[2] ) )

        sheet.append(rowData)

        wb.save( os.getcwd() + "/DataView.xlsx" )
        wb.close()

# ---------------------------------------------------- #
#                  MOLECULE GENERATION                 #
# ---------------------------------------------------- #

# gen base molecule array
def genBaseMoleculeArrays():

    print("-----------Gen Base Molecule Arrays--------------")

    for i in range(baseMoleculeCount):
        baseMoleculeArray.append(molecule(formation = "p"))

    tempArray = []
    tempArray_2 = []

    baseLen = len(baseMoleculeArray)

    order = 0

    moleculeCountLog.append(moleculeCounter)

    print("----------- Base Molecule Array --------------")

    for i in baseMoleculeArray:
        
        print(" > Mol: " + str(i.id))

    for x in range( 1 ,  baseLen  ):

         for y in range( 0 , x ):

               if np.random.random() < reactionChance:
                  
                    if np.random.random()*10 > separationChance_0_10:   # Integration

                        tempArray.append(molecule(parent1_Index = x,parent2_Index = y,formation = "i"))
                    else:
                        tempArray.append(molecule(parent1_Index = x,parent2_Index = y,formation = "s"))
                        tempArray.append(molecule(parent1_Index = x,parent2_Index = y,formation = "s"))
    
    chanceLog = []
    
    maxMolPerOrder = []

    maxMolPerOrder.append(20) # appending starting count of molecules

    for x in range(orderCount):

        # ------------------------------------------------------------------------------------------------------------- #
        probability = reactionChance - ( reactionChance / ( 1 + (reactionChanceMod/(1+x*x) ) ) )     
        #  in effect this is the real value for the gradient line 
        #  (gradient line of molecule count over order)
        # ------------------------------------------------------------------------------------------------------------- #
        maxMolPerOrder.append( (maxMolPerOrder[-1] + (probability*maxMolPerOrder[-1]*maxMolPerOrder[-1]))   )

    for x in range(len(maxMolPerOrder)):
        maxMolPerOrder[x] += 10

    chanceBreakLog = []
    broken = False

    while order < orderCount :

        print("-----------Order " + str(order) + " --------------")
        print("-----------Upper Block----------------------------")
        broken = False
        # ------------------------------------------------------------------------------------------------------------- #
        chance = reactionChance - (reactionChance / ( 1 + ((reactionChanceMod*rcm2)/(1+order*order)) ) ) 
        # to keep the molecule production close to the gradient line, the reaction chance modifier is multiplied by rcm2,
        # (gradient line of molecule count over order)
        # ------------------------------------------------------------------------------------------------------------- #
        chanceLog.append(chance)

        print( "reactionChance " + str( chance) )
        print()
        for x in range(len(tempArray)):


            for y in range( baseLen + len(derivedMoleculesArray )):

                 chance_ = chance

                 if broken == False and moleculeCounter > maxMolPerOrder[ order+1 ]: 
                     # +1 here bcs the maxMolPerOrder has an extra value at [0] representing the starting value of molecules
                     print(moleculeCounter)
                     print(maxMolPerOrder[ order+1 ])
                   
                     chance = 0
                     chanceBreakLog.append((order))
                     broken = True

                 if np.random.random() < chance_:
                    
                    if np.random.random()*10 > separationChance_0_10:   # Integration
                        #print("Integration")
                        tempArray_2.append( molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x ,parent2_Index = y,formation = "i") )

                    else:
                        #print("Separation")

                        tempArray_2.append( molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x ,parent2_Index = y,formation = "s") )
                        tempArray_2.append( molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x ,parent2_Index = y,formation = "s") )

        print("-----------Lower Block----------------------------")

        for x in range(1,len(tempArray)):
            
            for y in range(x):
                  
                 if np.random.random() < chance :
                  
                    if np.random.random()*10 > separationChance_0_10:   # Integration
                        #print("Integration")
                        tempArray_2.append(molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x , parent2_Index = baseLen + len(derivedMoleculesArray) + y,formation = "i"))
                    else:
                        #print("separation")
                        tempArray_2.append(molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x , parent2_Index = baseLen + len(derivedMoleculesArray) + y ,formation = "s"))
                        tempArray_2.append(molecule(parent1_Index = baseLen + len(derivedMoleculesArray) + x , parent2_Index = baseLen + len(derivedMoleculesArray) + y ,formation = "s"))

        #print("len temp array1 : " + str(len(tempArray)))
        for x in tempArray:
            derivedMoleculesArray.append(copy.deepcopy(x))
        tempArray.clear()

        #print("len temp array1 : " + str(len(tempArray)))

        #print("len temp array2 : " + str(len(tempArray_2)))
        for x in tempArray_2:
            tempArray.append(copy.deepcopy(x))
        tempArray_2.clear()
        #print("len temp array1 : " + str(len(tempArray)))
        #print("len temp array2 : " + str(len(tempArray_2)))

        moleculeCountLog.append(moleculeCounter)

        order+=1
    
    #print(">len temp array1 : " + str(len(tempArray)))
    #print(len(derivedMoleculesArray))

    #print(len(derivedMoleculesArray))
    # add the last molecules to the bucket
    for x in tempArray:
        derivedMoleculesArray.append(copy.deepcopy(x))
    tempArray.clear()
    #print(len(derivedMoleculesArray))


    #for x in derivedMoleculesArray:

    #    print("id : " + str(x.id) + " parent_1: " +  str(x.parent1_Index) + " parent_2: " +  str(x.parent2_Index))

    global globalMoleculeArray 
    globalMoleculeArray = baseMoleculeArray + derivedMoleculesArray

    print ( "total mol count : " + str(len(globalMoleculeArray )))

    print("moleculeCountLog : " + str(moleculeCountLog))
    print("maxMolPerOrder : " + str(maxMolPerOrder))
    print("chanceLog : " + str(chanceLog))
    print("chanceBreakLog : " + str(chanceBreakLog))


    print()

    for x in globalMoleculeArray :
        molecule.recomputInternalValues(x) # genBaseMoleculeArrays

    print(" genBaseMoleculeArrays -- end") 

# Compute Interaction Matrix
def computeInteractionMatrix():

    print("---------------------------------computeInteractionMatrix--------------------------------------")

    global interactionMatrix

    interactionMatrix = []
    #array = []
    for x in range(len(baseMoleculeArray) + len(derivedMoleculesArray)):

        #array.append([])
        interactionMatrix.append([])

        for y in range(len(baseMoleculeArray) + len(derivedMoleculesArray)):

            #array[-1].append("")
            interactionMatrix[-1].append(None)

    for x in range(len(baseMoleculeArray)):

        #array[x][x] = "-1,-1"
        interactionMatrix[x][x] =  ([x],0,0) 

    skipNext = False
    countNext = 0

    for x in derivedMoleculesArray:
       
        countNext +=1

        if skipNext :
            skipNext = False

        elif countNext < len(derivedMoleculesArray) and derivedMoleculesArray[countNext].parent1_Index == x.parent1_Index and derivedMoleculesArray[countNext].parent2_Index == x.parent2_Index :
            skipNext = True
            interactionMatrix[x.parent1_Index][x.parent2_Index] =  ( [ x.id , derivedMoleculesArray[countNext].id ]  , x.stoichiometry[0] , x.stoichiometry[1] ) 
            interactionMatrix[x.parent2_Index][x.parent1_Index] =  ( [ x.id , derivedMoleculesArray[countNext].id ]  , x.stoichiometry[0] , x.stoichiometry[1] ) 
        elif skipNext == False :
             interactionMatrix[x.parent1_Index][x.parent2_Index] =  (x.id,x.stoichiometry[0],x.stoichiometry[1]) 
             interactionMatrix[x.parent2_Index][x.parent1_Index] =  (x.id,x.stoichiometry[0],x.stoichiometry[1]) 
         
    print(" --------------------------------- END -------------------------------------- ") 

# Compute Molecule Reversal
def computeMoleculeReversal():
    print("computeMoleculeReversal()")
    global interactionMatrix
    global reversalCounter

    count = 0

    for x in globalMoleculeArray:
        print("count " + str(count))
        selectedMatchIndex = round( np.random.random() * moleculeCounter )
        attempts = 0
        while interactionMatrix[count][selectedMatchIndex-1] != None and attempts < 100:
            selectedMatchIndex = round( np.random.random() * moleculeCounter )
            attempts += 1
        if attempts < 100:
            print("attempts " + str(attempts))
            if x.myReversalType == reversalType.totalPreservation:
                reversalCounter += 1
                interactionMatrix[count][selectedMatchIndex -1] = ( [x.parent1_Index,x.parent2_Index],0,0 )
                interactionMatrix[selectedMatchIndex - 1][count ] = ( [x.parent1_Index,x.parent2_Index],0,0 )

            elif x.myReversalType == reversalType.rightPreserving:
                reversalCounter += 1
                interactionMatrix[count][selectedMatchIndex - 1 ] = ( [x.parent2_Index],0,0 )
                interactionMatrix[selectedMatchIndex - 1][count ] = ( [x.parent2_Index],0,0 )

            elif x.myReversalType == reversalType.leftPreserving:
                reversalCounter += 1
                interactionMatrix[count][selectedMatchIndex  - 1] = ( [x.parent1_Index],0,0 )
                interactionMatrix[selectedMatchIndex - 1][count ] = ( [x.parent1_Index],0,0 )
            else:
                pass

        count += 1

# plotInteractionChart
def plotInteractionChart():

    x = range(len(moleculeCountLog))
    plt.figure(figsize=(10, 6))
    plt.plot(x,moleculeCountLog)
    plt.show() 

## ----------------------------- Hash Functions and Eval Functions ---------------------------------- ##

hash_globalSpaceMod = 2
    
def evalInteraction(i,j):

    if interactionMatrix[ i ][ j ] != None and i != j:



        molArray = []
        if isinstance(interactionMatrix[i][j][0], int ):

            molArray.append( globalMoleculeArray[interactionMatrix[i][j][0]] )

        else:

            for x in interactionMatrix[i][j][0]:
                molArray.append( globalMoleculeArray[x] )
        
        StoichiometryQnt_1 = interactionMatrix[i][j][1]
        StoichiometryQnt_2 = interactionMatrix[i][j][2]
        if StoichiometryQnt_1 == 0:
            StoichiometryQnt_1 = 1

        if StoichiometryQnt_2 == 0:
            StoichiometryQnt_2 = 1


        return StoichiometryQnt_1 , StoichiometryQnt_2 , molArray , True  # StoichiometryQnt_1, StoichiometryQnt_2 , Mol calss , interaction Success  

    else:

        return 1,1,None,False # StoichiometryQnt_1, StoichiometryQnt_2 , Mol calss , interaction Success  

def promoterBindingAffinity(genePromoter_code,moleculeCode):

    print(" --------------------------------START------------------------------------- ")
    print(" function promoterBindingAffinity(x,y) ")
    print(" genePromoter_code : " + str(genePromoter_code))
    print(" moleculeCode : " + str(moleculeCode))
    print(" -------------------------------------------------------------------------- ")

    affinityArray = []

    debugArray = []
    debugArray.append([])

    affinityUnit = 1/len(genePromoter_code)

    for x in range(len(moleculeCode)):
        #print(" mol " + str(x))
        for y in range(len(genePromoter_code)):
            #print(" prom " + str(y))    

            if  moleculeCode[x] == genePromoter_code[y]:
                #print("match " + str(x) + " " + str(y))
                affinityArray.append(0)
                affinityArray[-1] += affinityUnit

               

                debugArray.append([])

                debugArray[-1].append( str( "mol[ " + str(x) + " ] " + "pro[ " + str(y) ) + " ]" )

                z = 1

                while z+x < len(moleculeCode) and z+y < len(genePromoter_code) :
                    
                    if  moleculeCode[x+z] == genePromoter_code[y+z]:
                        

                        
                        affinityArray[-1] += affinityUnit

                        debugArray[-1].append( str( "mol[ " + str(x+z) +" ] "+ "pro[ " + str(y+z) ) + " ]" )

                        z += 1

                    else:
                        z = 1000
                        break




    highestAffinity = 0

    for x in affinityArray :

        if x > highestAffinity:
            highestAffinity = x

    for i in debugArray:

        print(i)

    print("highestAffinity : " + str(highestAffinity))

    print(" ------------------------------------END-------------------------------------- ")

    highestAffinity = round(highestAffinity,3)

    return highestAffinity # promoterBindingAffinity, computes the binding affinity of a molecule to a target promoter gene
    
def geneticHashing(geneCode):

    string = ""
    for x in geneCode:
        
        string += str(x)

    #print("geneticHashing ( " + string + " ) " )
    hash_gene = hashlib.sha256( string.encode() )

    #print("hash_gene : " + str(hash_gene ))

    hash_int = int( hash_gene.hexdigest() , 16 )
    
    candidate_obj_Index = hash_int % moleculeCounter * hash_globalSpaceMod

    #print(str(len(globalMoleculeArray)))
    #print(str(moleculeCounter))
    #print(str(len(baseMoleculeArray)))

    if candidate_obj_Index < moleculeCounter :
         
        if candidate_obj_Index > remapTreshold:

            candidate_obj_Index = int( (candidate_obj_Index/moleculeCounter) * remapTreshold )

        print("candidate_obj_Index : " + str(candidate_obj_Index) + " | max(remapTreshold) : " + str(remapTreshold) )

        return candidate_obj_Index
    else : 
        print("invalid candidate object , geneCode points to no valid molecule" )
        return None # geneticHashing , System to map any given geneCode to a given molecule, current implementation give a random distribution per each SNP
