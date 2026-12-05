# -*- coding: mbcs -*-
# Inigo Llavori
# Surface Technologies Research Group
# Mondragon University (Basque Country, Spain)      
# illavori@mondragon.edu

# odbRead.py
# A script to read the Abaqus/CAE output database
import numpy as np
from odbAccess import *

odbName 	= open("odbName.txt", "r")
odbName 	= odbName.readline()
odb 		= openOdb(path=odbName)


cycle 	= open("cycle.txt", "r")
cycle 	= cycle.readline()

# Open files to write initial unworn flat and cylinder contact surface
ifSurface 	= open('wearFlatSurfaceCycle_'+cycle+'.txt','w')
icSurface 	= open('wearCylinderSurfaceCycle_'+cycle+'.txt','w')

cStress 		= open('cStress_'+cycle+'.txt','w')


# Create a variable that refers to the frame 0 of the first step.
frame 				= odb.steps['frettingWearCycle'].frames[-1]
coord 				= frame.fieldOutputs['COORD']

flatSurface			= odb.rootAssembly.nodeSets['ADAPTN']
cylinderSurface		= odb.rootAssembly.nodeSets['ADAPTMN']

cpress				= frame.fieldOutputs['CPRESS']
cshear1				= frame.fieldOutputs['CSHEAR1']
cslip1				= frame.fieldOutputs['CSLIP1']

surfaceFlatCoord	= coord.getSubset(region=flatSurface, position=NODAL)
surfaceCylinderCoord= coord.getSubset(region=cylinderSurface, position=NODAL)

cpressNode 			= cpress.getSubset(region=flatSurface,position=NODAL)
cshear1Node 		= cshear1.getSubset(region=flatSurface,position=NODAL)
cslip1Node 			= cslip1.getSubset(region=flatSurface,position=NODAL)



# Finally, print some nodes
flatCoord  		= []
cylinderCoord 	= []

cpressValues 	= []
cshear1Values 	= []
cslip1Values 	= []

for v in surfaceFlatCoord.values:
	flatCoord.append([v.nodeLabel,v.data[0],v.data[1]])

for v in surfaceCylinderCoord.values:
	cylinderCoord.append([v.nodeLabel,v.data[0],v.data[1]])

for v in cpressNode.values:
	cpressValues.append([v.nodeLabel,v.data ])

for v in cshear1Node.values:
	cshear1Values.append([v.nodeLabel,v.data ])

for v in cslip1Node.values:
	cslip1Values.append([v.nodeLabel,v.data ])


for ii in range(len(flatCoord)):
	ifSurface.write( 	str(int(flatCoord[ii][0])) +',   '+\
			 			str(flatCoord[ii][1]) +',   '+\
			 			str(flatCoord[ii][2]) + '\n') 		


for ii in range(len(cylinderCoord)):
	icSurface.write( 	str(int(cylinderCoord[ii][0])) +',   '+\
			 			str(cylinderCoord[ii][1]) +',   '+\
			 			str(cylinderCoord[ii][2]) + '\n') 

for ii in range(len(cpressValues)):
	cStress.write( 	str(int(cpressValues[ii][0])) +',   '+\
			 			str(cpressValues[ii][1]) +',   '+\
			 			str(cshear1Values[ii][1]) +',   '+\
			 			str(cslip1Values[ii][1]) + '\n') 

ifSurface.close()
icSurface.close()	
cStress.close()

odb.close()

