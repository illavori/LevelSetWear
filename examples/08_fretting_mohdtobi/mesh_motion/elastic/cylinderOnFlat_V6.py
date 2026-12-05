# -*- coding: mbcs -*-
# Inigo Llavori
# Surface Technologies Research Group
# Mondragon University (Basque Country, Spain)      
# illavori@mondragon.edu

# -*- coding: mbcs -*-
from abaqus import *
from abaqusConstants import *
from part import *
from material import *
from section import *
from optimization import *
from assembly import *
from step import *
from interaction import *
from load import *
from mesh import *
from job import *
from sketch import *
from visualization import *
from connectorBehavior import *

# Python mathematical library
import numpy as np

data        = np.genfromtxt('data'     , dtype= float, delimiter=","   )
# cylinder and flat geometry dimensions
cylinderR 	= data[0]#6.0
flatWidth 	= data[1]#12.0
flatHeight 	= data[2]#6.0

# wear box dimensions
wearBoxWidth	= data[3]#3.0
wearBoxHeight	= data[4]#0.5

#wear box element length
meshSize	= data[5]# 0.05

# Material data
material 	= 'Material'
eModulus 	= data[6]#127000.0 # MPa
pss 		= data[7]#0.28

# Tribology data
CoF         = data[8]#0.8

# Test data
contactLoad     = data[9]#50.0
dispAmp         = data[10]#0.1

# Simulation data
cycleIncr       = int(data[11])#40


################# CYLINDER GEOMETRY ############################
mdb.models['Model-1'].ConstrainedSketch(name='__profile__', sheetSize=200.0)
mdb.models['Model-1'].sketches['__profile__'].ArcByCenterEnds(center=(0.0, cylinderR)
    , direction=CLOCKWISE, point1=(cylinderR, cylinderR), point2=(-cylinderR, cylinderR))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-cylinderR, cylinderR), point2=(
    cylinderR, cylinderR))
mdb.models['Model-1'].sketches['__profile__'].geometry.findAt((0.0, cylinderR))
mdb.models['Model-1'].sketches['__profile__'].HorizontalConstraint(
    addUndoState=False, entity=
    mdb.models['Model-1'].sketches['__profile__'].geometry.findAt((0.0, cylinderR), 
    ))
mdb.models['Model-1'].Part(dimensionality=TWO_D_PLANAR, name='CYLINDER', type=
    DEFORMABLE_BODY)
mdb.models['Model-1'].parts['CYLINDER'].BaseShell(sketch=
    mdb.models['Model-1'].sketches['__profile__'])
del mdb.models['Model-1'].sketches['__profile__']
################# CYLINDER GEOMETRY ############################

################# WEAR BOX PARTITION ##############################
innerCylinder 	= cylinderR-wearBoxHeight
height 			= cylinderR-innerCylinder*np.cos(np.arcsin((wearBoxWidth/2.0)/innerCylinder))

mdb.models['Model-1'].ConstrainedSketch(gridSpacing=0.67, name='__profile__', 
    sheetSize=26.83, transform=
    mdb.models['Model-1'].parts['CYLINDER'].MakeSketchTransform(
    sketchPlane=mdb.models['Model-1'].parts['CYLINDER'].faces.findAt((1.965946, 
    5.632501, 0.0), (0.0, 0.0, 1.0)), sketchPlaneSide=SIDE1, 
    sketchOrientation=RIGHT, origin=(0.0, 0.0, 0.0)))
mdb.models['Model-1'].parts['CYLINDER'].projectReferencesOntoSketch(filter=
    COPLANAR_EDGES, sketch=mdb.models['Model-1'].sketches['__profile__'])
mdb.models['Model-1'].sketches['__profile__'].ArcByCenterEnds(center=(
    0, cylinderR), direction=CLOCKWISE, point1=(wearBoxWidth/2.0, height), 
    point2=(-wearBoxWidth/2.0, height))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-wearBoxWidth/2.0, height), point2=
    (-wearBoxWidth/2.0, 0))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(wearBoxWidth/2.0, height), point2=(
    wearBoxWidth/2.0, 0))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-wearBoxWidth/2.0, height), point2=
    (-((cylinderR-wearBoxWidth/2.0)/2.0+wearBoxWidth/2.0), cylinderR))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(wearBoxWidth/2.0, height), point2=(
    ((cylinderR-wearBoxWidth/2.0)/2.0+wearBoxWidth/2.0), cylinderR))
mdb.models['Model-1'].parts['CYLINDER'].PartitionFaceBySketch(faces=
    mdb.models['Model-1'].parts['CYLINDER'].faces.findAt(((1.965946, 5.632501, 
    0.0), )), sketch=mdb.models['Model-1'].sketches['__profile__'])
del mdb.models['Model-1'].sketches['__profile__']
################# WEAR BOX PARTITION ##############################

###################### MESH CONTROL #########################
mdb.models['Model-1'].parts['CYLINDER'].setMeshControls(elemShape=QUAD, 
    regions=mdb.models['Model-1'].parts['CYLINDER'].faces.getSequenceFromMask((
    '[#8 ]', ), ), technique=STRUCTURED)
mdb.models['Model-1'].parts['CYLINDER'].setMeshControls(regions=
    mdb.models['Model-1'].parts['CYLINDER'].faces.getSequenceFromMask(('[#7 ]', 
    ), ), technique=SWEEP)
###################### MESH CONTROL #########################

###################### ELEMENT TYPE #########################
mdb.models['Model-1'].parts['CYLINDER'].setElementType(elemTypes=(ElemType(
    elemCode=CPE4, elemLibrary=STANDARD), ElemType(elemCode=CPE3, 
    elemLibrary=STANDARD)), regions=(
    mdb.models['Model-1'].parts['CYLINDER'].faces.getSequenceFromMask(('[#f ]', 
    ), ), ))
###################### ELEMENT TYPE #########################

################# SEED WEAR BOX  CYLINDER ##############################
angle 		= 2*np.arcsin((wearBoxWidth/2.0)/cylinderR)
outerPerim 	= angle*cylinderR
# nElem 		= int(np.rint(outerPerim /meshSize))

y=int(np.rint(outerPerim /meshSize))
x=int(int(np.rint(outerPerim /meshSize))/2)*2; 
if(x==y):  
    nElem       = int(np.rint(outerPerim /meshSize))  
else:  
    nElem       = int(np.rint(outerPerim /meshSize))+1

wearNodes       = nElem +1


mdb.models['Model-1'].parts['CYLINDER'].seedEdgeByNumber(constraint=FINER, 
    edges=mdb.models['Model-1'].parts['CYLINDER'].edges.getSequenceFromMask((
    '[#402 ]', ), ), number=nElem)

nElem 		= int(np.rint(wearBoxHeight/meshSize))

mdb.models['Model-1'].parts['CYLINDER'].seedEdgeByNumber(constraint=FINER, 
    edges=mdb.models['Model-1'].parts['CYLINDER'].edges.getSequenceFromMask((
    '[#90 ]', ), ), number=nElem)
################# SEED WEAR BOX  CYLINDER ##############################

################# SEED OUTER PART CYLINDER ##############################
mdb.models['Model-1'].parts['CYLINDER'].seedEdgeByBias(biasMethod=SINGLE, 
    constraint=FINER, end1Edges=
    mdb.models['Model-1'].parts['CYLINDER'].edges.getSequenceFromMask((
    '[#200 ]', ), ), number=20, ratio=10.0)
################# SEED OUTER PART CYLINDER ##############################

################# GENERATE MESH ##############################
mdb.models['Model-1'].parts['CYLINDER'].generateMesh()
################# GENERATE MESH ##############################

################# FLAT GEOMETRY ############################
mdb.models['Model-1'].ConstrainedSketch(name='__profile__', sheetSize=200.0)
mdb.models['Model-1'].sketches['__profile__'].rectangle(point1=(-flatWidth/2.0, 0.0), 
    point2=(flatWidth/2.0, -flatHeight))
mdb.models['Model-1'].Part(dimensionality=TWO_D_PLANAR, name='FLAT', type=
    DEFORMABLE_BODY)
mdb.models['Model-1'].parts['FLAT'].BaseShell(sketch=
    mdb.models['Model-1'].sketches['__profile__'])
################# FLAT GEOMETRY ############################

################# WEAR BOX PARTITION ##############################
mdb.models['Model-1'].ConstrainedSketch(gridSpacing=0.67, name='__profile__', 
    sheetSize=26.83, transform=
    mdb.models['Model-1'].parts['FLAT'].MakeSketchTransform(
    sketchPlane=mdb.models['Model-1'].parts['FLAT'].faces[0], 
    sketchPlaneSide=SIDE1, sketchOrientation=RIGHT, origin=(0.0, 0.0, 0.0)))
mdb.models['Model-1'].parts['FLAT'].projectReferencesOntoSketch(filter=
    COPLANAR_EDGES, sketch=mdb.models['Model-1'].sketches['__profile__'])
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-wearBoxWidth/2.0, 0.0), point2=(
    -wearBoxWidth/2.0, -wearBoxHeight))
mdb.models['Model-1'].sketches['__profile__'].VerticalConstraint(addUndoState=
    False, entity=mdb.models['Model-1'].sketches['__profile__'].geometry[6])
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-wearBoxWidth/2.0, -wearBoxHeight), point2=(
    wearBoxWidth/2.0, -wearBoxHeight))
mdb.models['Model-1'].sketches['__profile__'].HorizontalConstraint(
    addUndoState=False, entity=
    mdb.models['Model-1'].sketches['__profile__'].geometry[7])
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(wearBoxWidth/2.0, -wearBoxHeight), point2=(
    wearBoxWidth/2.0, 0.0))
mdb.models['Model-1'].sketches['__profile__'].VerticalConstraint(addUndoState=
    False, entity=mdb.models['Model-1'].sketches['__profile__'].geometry[8])
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(-wearBoxWidth/2.0, -wearBoxHeight), point2=(
    -flatWidth/2.0, -flatHeight))
mdb.models['Model-1'].sketches['__profile__'].Line(point1=(wearBoxWidth/2.0, -wearBoxHeight), point2=(
    flatWidth/2.0, -flatHeight))
mdb.models['Model-1'].parts['FLAT'].PartitionFaceBySketch(faces=
    mdb.models['Model-1'].parts['FLAT'].faces.getSequenceFromMask(('[#1 ]', ), 
    ), sketch=mdb.models['Model-1'].sketches['__profile__'])
del mdb.models['Model-1'].sketches['__profile__']
################# WEAR BOX PARTITION ##############################

###################### MESH CONTROL #########################
mdb.models['Model-1'].parts['FLAT'].setMeshControls(elemShape=QUAD, regions=
    mdb.models['Model-1'].parts['FLAT'].faces.getSequenceFromMask(('[#8 ]', ), 
    ), technique=STRUCTURED)
mdb.models['Model-1'].parts['FLAT'].setMeshControls(elemShape=QUAD, regions=
    mdb.models['Model-1'].parts['FLAT'].faces.getSequenceFromMask(('[#7 ]', ), 
    ), technique=SWEEP)
###################### MESH CONTROL #########################

###################### ELEMENT TYPE #########################
mdb.models['Model-1'].parts['FLAT'].setElementType(elemTypes=(ElemType(
    elemCode=CPE4, elemLibrary=STANDARD), ElemType(elemCode=CPE3, 
    elemLibrary=STANDARD)), regions=(
    mdb.models['Model-1'].parts['FLAT'].faces.getSequenceFromMask(('[#f ]', ), 
    ), ))
###################### ELEMENT TYPE #########################

################# SEED WEAR BOX  CYLINDER ##############################
nElem 		= int(np.rint(wearBoxWidth/meshSize))


wearNodes   = wearNodes+nElem+1
# (nNodeWear.txt / totalSlip.txt no longer needed: the wear subroutine
#  keeps its own slip reference per node)

mdb.models['Model-1'].parts['FLAT'].seedEdgeByNumber(constraint=FINER, edges=
    mdb.models['Model-1'].parts['FLAT'].edges.getSequenceFromMask(('[#402 ]', 
    ), ), number=nElem)

nElem 		= int(np.rint(wearBoxHeight/meshSize))

mdb.models['Model-1'].parts['FLAT'].seedEdgeByNumber(constraint=FINER, edges=
    mdb.models['Model-1'].parts['FLAT'].edges.getSequenceFromMask(('[#90 ]', ), 
    ), number=nElem)
################# SEED WEAR BOX  CYLINDER ##############################

################# SEED OUTER PART CYLINDER ##############################
mdb.models['Model-1'].parts['FLAT'].seedEdgeByBias(biasMethod=SINGLE, 
    constraint=FINER, end1Edges=
    mdb.models['Model-1'].parts['FLAT'].edges.getSequenceFromMask(('[#20 ]', ), 
    ), number=20, ratio=10.0)
################# SEED OUTER PART CYLINDER ##############################

################# GENERATE MESH ##############################
mdb.models['Model-1'].parts['FLAT'].generateMesh()
################# GENERATE MESH ##############################

################# MATERIAL  AND SECTION DEFINITION ##############################
mdb.models['Model-1'].Material(name=material)
mdb.models['Model-1'].materials[material].Elastic(table=((eModulus, pss), 
    ))
mdb.models['Model-1'].HomogeneousSolidSection(material=material, name=
    material, thickness=None)
################# MATERIAL  AND SECTION DEFINITION ##############################

################# SECTION ASSIGNMENTS ##############################
mdb.models['Model-1'].parts['CYLINDER'].Set(faces=
    mdb.models['Model-1'].parts['CYLINDER'].faces.getSequenceFromMask(('[#f ]', 
    ), ), name='Set-8')
mdb.models['Model-1'].parts['CYLINDER'].SectionAssignment(offset=0.0, 
    offsetField='', offsetType=MIDDLE_SURFACE, region=
    mdb.models['Model-1'].parts['CYLINDER'].sets['Set-8'], sectionName=
    material, thicknessAssignment=FROM_SECTION)
mdb.models['Model-1'].parts['FLAT'].Set(faces=
    mdb.models['Model-1'].parts['FLAT'].faces.getSequenceFromMask(('[#f ]', ), 
    ), name='Set-8')
mdb.models['Model-1'].parts['FLAT'].SectionAssignment(offset=0.0, offsetField=
    '', offsetType=MIDDLE_SURFACE, region=
    mdb.models['Model-1'].parts['FLAT'].sets['Set-8'], sectionName=material, 
    thicknessAssignment=FROM_SECTION)
################# SECTION ASSIGNMENTS ##############################

######################### ASSEMBLY #################################
mdb.models['Model-1'].rootAssembly.DatumCsysByDefault(CARTESIAN)
mdb.models['Model-1'].rootAssembly.Instance(dependent=ON, name='CYLINDER-1', 
    part=mdb.models['Model-1'].parts['CYLINDER'])
mdb.models['Model-1'].rootAssembly.Instance(dependent=ON, name='FLAT-1', part=
    mdb.models['Model-1'].parts['FLAT'])
######################### ASSEMBLY #################################

###################REFERENCE POINTS ##########################
mdb.models['Model-1'].rootAssembly.ReferencePoint(point=(0.0, cylinderR+1, 0.0))
mdb.models['Model-1'].rootAssembly.Set(name='QPOINT', referencePoints=(
    mdb.models['Model-1'].rootAssembly.referencePoints[6], ))
mdb.models['Model-1'].rootAssembly.ReferencePoint(point=(0.0, -(flatHeight+1), 0.0))
mdb.models['Model-1'].rootAssembly.Set(name='DISP', referencePoints=(
    mdb.models['Model-1'].rootAssembly.referencePoints[8], ))
################### UPPER REFERENCE POINT ##########################


############################ MPC TIE ###############################

mdb.models['Model-1'].rootAssembly.Surface(name='cylinderUpperSurface', side1Edges=
    mdb.models['Model-1'].rootAssembly.instances['CYLINDER-1'].edges.getSequenceFromMask(
    ('[#148 ]', ), ))
mdb.models['Model-1'].Coupling(controlPoint=
    mdb.models['Model-1'].rootAssembly.sets['QPOINT'], couplingType=KINEMATIC, 
    influenceRadius=WHOLE_SURFACE, localCsys=None, name='couplingCylinder', 
    surface=mdb.models['Model-1'].rootAssembly.surfaces['cylinderUpperSurface'], u1=ON, u2=
    ON, ur3=ON)

mdb.models['Model-1'].rootAssembly.Surface(name='flatLowerSurface', side1Edges=
    mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].edges.getSequenceFromMask(
    ('[#8 ]', ), ))
mdb.models['Model-1'].Coupling(controlPoint=
    mdb.models['Model-1'].rootAssembly.sets['DISP'], couplingType=KINEMATIC, 
    influenceRadius=WHOLE_SURFACE, localCsys=None, name='couplingFlat', 
    surface=mdb.models['Model-1'].rootAssembly.surfaces['flatLowerSurface'], u1=ON, u2=
    ON, ur3=ON)
############################ MPC TIE ###############################

###################### CONTACT INTERACTION #########################
mdb.models['Model-1'].ContactProperty('CONTACT_PROP')
mdb.models['Model-1'].interactionProperties['CONTACT_PROP'].TangentialBehavior(
    dependencies=0, directionality=ISOTROPIC, formulation=LAGRANGE, 
    pressureDependency=OFF, shearStressLimit=None, slipRateDependency=OFF, 
    table=((CoF, ), ), temperatureDependency=OFF)
mdb.models['Model-1'].interactionProperties['CONTACT_PROP'].NormalBehavior(
    allowSeparation=ON, constraintEnforcementMethod=DIRECT, 
    pressureOverclosure=HARD)
mdb.models['Model-1'].StdContactControl(name='ContCtrl-1', stabilizeChoice=
    AUTOMATIC)
mdb.models['Model-1'].rootAssembly.Surface(name='m_Surf-1', side1Edges=
    mdb.models['Model-1'].rootAssembly.instances['CYLINDER-1'].edges.getSequenceFromMask(
    ('[#400 ]', ), ))
mdb.models['Model-1'].rootAssembly.Surface(name='s_Surf-1', side1Edges=
    mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].edges.getSequenceFromMask(
    ('[#400 ]', ), ))
mdb.models['Model-1'].SurfaceToSurfaceContactStd(adjustMethod=NONE, 
    clearanceRegion=None, createStepName=
    'Initial', datumAxis=None, initialClearance=OMIT, interactionProperty=
    'CONTACT_PROP', master=
    mdb.models['Model-1'].rootAssembly.surfaces['m_Surf-1'], name='CONTACT_INT'
    , slave=mdb.models['Model-1'].rootAssembly.surfaces['s_Surf-1'], sliding=
    FINITE, thickness=ON)
###################### CONTACT INTERACTION #########################

######################## DEFINE WEAR SETS ##########################
mdb.models['Model-1'].rootAssembly.Set(edges=
    mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].edges.getSequenceFromMask(
    ('[#400 ]', ), ), name='ADAPTN')
mdb.models['Model-1'].rootAssembly.Set(edges=
    mdb.models['Model-1'].rootAssembly.instances['CYLINDER-1'].edges.getSequenceFromMask(
    ('[#400 ]', ), ), name='ADAPTMN')
mdb.models['Model-1'].rootAssembly.Set(faces=
    mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].faces.getSequenceFromMask(
    ('[#8 ]', ), ), name='ADAPTE')
mdb.models['Model-1'].rootAssembly.Set(faces=
    mdb.models['Model-1'].rootAssembly.instances['CYLINDER-1'].faces.getSequenceFromMask(
    ('[#8 ]', ), ), name='ADAPTME')
######################## DEFINE WEAR SETS ##########################

################ DEFINE FLAT AND CYLINDER  SET #####################
mdb.models['Model-1'].rootAssembly.Set(faces=
    mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].faces.getSequenceFromMask(
    ('[#f ]', ), ), name='FLATNODES')

mdb.models['Model-1'].rootAssembly.Set(faces=
    mdb.models['Model-1'].rootAssembly.instances['CYLINDER-1'].faces.getSequenceFromMask(
    ('[#f ]', ), ), name='CYLINDERNODES')
################ DEFINE FLAT AND CYLINDER  SET #####################

##################### AMPLITUDE DEFINITION #########################
mdb.models['Model-1'].TabularAmplitude(data=((0.0, 0.0), (cycleIncr/4, 1.0), (cycleIncr/2, 
    0.0), (3*cycleIncr/4, -1.0), (cycleIncr, 0.0), (cycleIncr+1, 0.0)), name='STROKE', smooth=
    SOLVER_DEFAULT, timeSpan=STEP)
##################### AMPLITUDE DEFINITION #########################

############################ INITIAL BC'S ##########################
mdb.models['Model-1'].DisplacementBC(amplitude=UNSET, createStepName='Initial', 
    distributionType=UNIFORM, fieldName='', localCsys=None, name='CYLINDER', 
    region=mdb.models['Model-1'].rootAssembly.sets['QPOINT'], u1=SET, u2=UNSET, 
    ur3=SET)
# mdb.models['Model-1'].rootAssembly.Set(edges=
#     mdb.models['Model-1'].rootAssembly.instances['FLAT-1'].edges.getSequenceFromMask(
#     ('[#148 ]', ), ), name='Set-7')
# mdb.models['Model-1'].DisplacementBC(amplitude=UNSET, createStepName='Initial', 
#     distributionType=UNIFORM, fieldName='', localCsys=None, name='FLAT', 
#     region=mdb.models['Model-1'].rootAssembly.sets['Set-7'], u1=SET, u2=SET, 
#     ur3=SET)
mdb.models['Model-1'].DisplacementBC(amplitude=UNSET, createStepName='Initial', 
    distributionType=UNIFORM, fieldName='', localCsys=None, name='FLAT', 
    region=mdb.models['Model-1'].rootAssembly.sets['DISP'], u1=SET, u2=SET, 
    ur3=SET)
############################ INITIAL BC'S ##########################

############################ CONTACT STEP ##########################
mdb.models['Model-1'].StaticStep(initialInc=0.25, name='CONTACT', nlgeom=ON, 
    previous='Initial')
# contact controls cannot be assigned in the Initial step
mdb.models['Model-1'].interactions['CONTACT_INT'].setValuesInStep(
    stepName='CONTACT', contactControls='ContCtrl-1')
mdb.models['Model-1'].ConcentratedForce(cf2=-contactLoad, createStepName='CONTACT', 
    distributionType=UNIFORM, field='', localCsys=None, name='CONTACT_LOAD', 
    region=mdb.models['Model-1'].rootAssembly.sets['QPOINT'])
############################ CONTACT STEP ##########################

####################### FRETTING PRELOAD STEP ######################
mdb.models['Model-1'].StaticStep(initialInc=1.0, maxInc=1.0, minInc=0.00041, 
    name='FRETTING_CYCLE', previous='CONTACT', timePeriod=cycleIncr+1)
mdb.models['Model-1'].boundaryConditions['FLAT'].setValuesInStep(amplitude=
    'STROKE', stepName='FRETTING_CYCLE', u1=dispAmp)
mdb.models['Model-1'].steps['FRETTING_CYCLE'].setValues(maxNumInc=1000)
####################### FRETTING PRELOAD STEP ######################

########################## REQUEST RESTART #########################
# restart data only at the end of the step (the next job restarts from there)
mdb.models['Model-1'].steps['FRETTING_CYCLE'].Restart(frequency=0,
    numberIntervals=1, overlay=OFF, timeMarks=OFF)
mdb.models['Model-1'].fieldOutputRequests['F-Output-1'].setValuesInStep(
    stepName='FRETTING_CYCLE', frequency=10,
    variables=('S', 'E', 'U', 'RF', 'CSTRESS', 'CDISP'))
########################## REQUEST RESTART #########################

#################### fIELD VARIABLE FOR FLATNODES ##################
# mdb.models['Model-1'].FieldOutputRequest(createStepName='FRETTING_CYCLE', name=
#     'F-Output-2', rebar=EXCLUDE, region=
#     mdb.models['Model-1'].rootAssembly.sets['CYLINDERNODES'], sectionPoints=
#     DEFAULT, variables=('COORD', ))
# mdb.models['Model-1'].FieldOutputRequest(createStepName='FRETTING_CYCLE', name=
#     'F-Output-3', rebar=EXCLUDE, region=
#     mdb.models['Model-1'].rootAssembly.sets['FLATNODES'], sectionPoints=
#     DEFAULT, variables=('COORD', ))

mdb.models['Model-1'].FieldOutputRequest(createStepName='CONTACT', name=
    'F-Output-2', rebar=EXCLUDE, region=
    mdb.models['Model-1'].rootAssembly.sets['CYLINDERNODES'], sectionPoints=
    DEFAULT, variables=('COORD', ))
mdb.models['Model-1'].FieldOutputRequest(createStepName='CONTACT', name=
    'F-Output-3', rebar=EXCLUDE, region=
    mdb.models['Model-1'].rootAssembly.sets['FLATNODES'], sectionPoints=
    DEFAULT, variables=('COORD', ))
mdb.models['Model-1'].FieldOutputRequest(createStepName='CONTACT', name=
    'F-Output-4', rebar=EXCLUDE, region=
    mdb.models['Model-1'].rootAssembly.sets['ADAPTN'], sectionPoints=
    DEFAULT, variables=('COORD', ))
mdb.models['Model-1'].FieldOutputRequest(createStepName='CONTACT', name=
    'F-Output-5', rebar=EXCLUDE, region=
    mdb.models['Model-1'].rootAssembly.sets['ADAPTMN'], sectionPoints=
    DEFAULT, variables=('COORD', ))
#################### fIELD VARIABLE FOR FLATNODES ##################

########################### CREATE JOB #############################
mdb.Job(atTime=None, contactPrint=OFF, description='', echoPrint=OFF, 
    explicitPrecision=SINGLE, getMemoryFromAnalysis=True, historyPrint=OFF, 
    memory=90, memoryUnits=PERCENTAGE, model='Model-1', modelPrint=OFF, 
    multiprocessingMode=DEFAULT, name='frettingWear', nodalOutputPrecision=SINGLE, 
    numCpus=1, numGPUs=0, queue=None, resultsFormat=ODB, scratch='', type=
    ANALYSIS, userSubroutine='', waitHours=0, waitMinutes=0)
########################### CREATE JOB #############################

################################# CREATE JOB ######################################
mdb.jobs['frettingWear'].writeInput(consistencyChecking=OFF)


mdb.saveAs('frettingWear')