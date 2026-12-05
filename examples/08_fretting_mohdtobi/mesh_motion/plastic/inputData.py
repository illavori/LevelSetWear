# -*- coding: mbcs -*-
# Partial slip fretting wear test of Mohd Tobi et al. (Wear 267:270, 2009),
# 300000 cycles, mesh-motion model (UMESHMOTION), elastic-plastic material.

def modelParameters():

	testName		= 'TOB_P'
	scriptName 		= 'cylinderOnFlat_V6.py'
	wearSubroutine 	= 'umeshArchard2D'
	abqVersion 		= 'abq2020'
	cpus 			= '1'
	currentCycle 	= 0
	totalCycles 	= 300000.0
	cycleJump 		= 3000
	hTarget 		= 0.001

	# wear coefficients (MPa^-1): flat, cylinder
	ADAPTN 			= 4.5000e-08
	ADAPTMN			= 4.5000e-08

	# geometry (mm)
	cylinderR 		= 6.0000
	flatWidth 		= 12.0
	flatHeight 		= 6.0
	wearBoxWidth	= 1.0
	wearBoxHeight	= 0.2
	meshSize		= 0.01
	# material
	eModulus 		= 115000.0
	pss 			= 0.342
	# tribology and test
	CoF        		= 0.9
	contactLoad     = 100.0000	# N/mm
	dispAmp         = 0.004
	cycleIncr       = 100

	data	= open('data','w')
	for v in (cylinderR, flatWidth, flatHeight, wearBoxWidth, wearBoxHeight,
			  meshSize, eModulus, pss, CoF, contactLoad, dispAmp, cycleIncr):
		data.write(str(v)+'\n')
	data.close()

	return(	testName,scriptName,wearSubroutine	\
			,abqVersion,cpus,currentCycle		\
			,totalCycles,cycleJump,hTarget		\
			,ADAPTN,ADAPTMN,dispAmp,cycleIncr)
