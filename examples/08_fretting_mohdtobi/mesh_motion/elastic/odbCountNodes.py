# -*- coding: mbcs -*-
# Inigo Llavori
# Surface Technologies Research Group
# Mondragon University (Basque Country, Spain)      
# illavori@mondragon.edu

# odbRead.py
# A script to read the Abaqus/CAE output database
import numpy as np
from odbAccess import *

odb 		= openOdb(path='frettingWear.odb')

# Open files to write initial unworn flat and cylinder contact surface
ifSurface 	= open('initialFlatSurface.txt','w')
icSurface 	= open('initialCylinderSurface.txt','w')

# Create a variable that refers to the frame 0 of the first step.
frame 				= odb.steps['CONTACT'].frames[0]
coord 				= frame.fieldOutputs['COORD']

flatSurface			= odb.rootAssembly.nodeSets['ADAPTN']
cylinderSurface		= odb.rootAssembly.nodeSets['ADAPTMN']

surfaceFlatCoord	= coord.getSubset(region=flatSurface, position=NODAL)
surfaceCylinderCoord= coord.getSubset(region=cylinderSurface, position=NODAL)


# Finally, print some nodes
flatCoord  		= []
cylinderCoord 	= []

for v in surfaceFlatCoord.values:
	flatCoord.append([v.nodeLabel,v.data[0],v.data[1]])

for v in surfaceCylinderCoord.values:
	cylinderCoord.append([v.nodeLabel,v.data[0],v.data[1]])

for ii in range(len(flatCoord)):
	ifSurface.write( 	str(int(flatCoord[ii][0])) +',   '+\
			 			str(flatCoord[ii][1]) +',   '+\
			 			str(flatCoord[ii][2]) + '\n') 		


for ii in range(len(cylinderCoord)):
	icSurface.write( 	str(int(cylinderCoord[ii][0])) +',   '+\
			 			str(cylinderCoord[ii][1]) +',   '+\
			 			str(cylinderCoord[ii][2]) + '\n') 

ifSurface.close()
icSurface.close()	


# Open files to write flat and cylinder total nodes
nCNodes 	= open('cylinderNodes.txt','w')
nFNodes 	= open('flatNodes.txt','w')

frame = odb.steps['FRETTING_CYCLE'].frames[-1]

# Create a variable that refers to the coordinates 'COORD'

coord 	= frame.fieldOutputs['COORD']

# Create a variable that refers to the node set 'FLATNODES'
cylinderNodes	= odb.rootAssembly.nodeSets['CYLINDERNODES']
flatNodes		= odb.rootAssembly.nodeSets['FLATNODES']

# Create a variable 
cNodes	 	= coord.getSubset(region=cylinderNodes, position=NODAL)
fNodes	 	= coord.getSubset(region=flatNodes, position=NODAL)

ii = 0
jj = 0

# Finally, print some nodes
for v in cNodes.values:
	ii +=1

for v in fNodes.values:
	jj +=1

nCNodes.write(str(ii))
nFNodes.write(str(jj))

# Close files
nCNodes.close()
odb.close()

