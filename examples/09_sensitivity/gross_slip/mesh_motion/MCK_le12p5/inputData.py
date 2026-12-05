# -*- coding: mbcs -*-
# Fretting wear test of McColl et al. (Wear 256:1114, 2004), 185 N case,
# mesh-motion model (UMESHMOTION), elements of 12.5 um.

def modelParameters():

	testName		= 'MCK_le12p5'
	scriptName 		= 'cylinderOnFlat_V6.py'
	wearSubroutine 	= 'umeshArchard2D'
	abqVersion 		= 'abq2020'
	cpus 			= '1'
	currentCycle 	= 0
	totalCycles 	= 18000.0
	cycleJump 		= 100
	hTarget 		= 0.001

	# wear coefficients (MPa^-1): flat, cylinder
	ADAPTN 			= 2.9000e-08
	ADAPTMN			= 1.9000e-08

	# geometry (mm)
	cylinderR 		= 6.0000
	flatWidth 		= 12.0
	flatHeight 		= 6.0
	wearBoxWidth	= 1.0
	wearBoxHeight	= 0.2
	meshSize		= 0.0125
	# material
	eModulus 		= 200000.0
	pss 			= 0.3
	# tribology and test
	CoF        		= 0.9
	contactLoad     = 18.5000	# N/mm
	dispAmp         = 0.025
	cycleIncr       = 40

	data	= open('data','w')
	for v in (cylinderR, flatWidth, flatHeight, wearBoxWidth, wearBoxHeight,
			  meshSize, eModulus, pss, CoF, contactLoad, dispAmp, cycleIncr):
		data.write(str(v)+'\n')
	data.close()

	return(	testName,scriptName,wearSubroutine	\
			,abqVersion,cpus,currentCycle		\
			,totalCycles,cycleJump,hTarget		\
			,ADAPTN,ADAPTMN,dispAmp,cycleIncr)
