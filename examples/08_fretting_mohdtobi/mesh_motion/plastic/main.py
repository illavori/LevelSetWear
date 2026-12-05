# -*- coding: mbcs -*-
# Inigo Llavori
# Mondragon University (Basque Country, Spain)      
# illavori@mondragon.edu


import sys, string, os, itertools,shutil,time
import numpy as np
# from matplotlib import pyplot as plt
import filesManagement


# 0 no sim, 1 do sim
sim = 1
#test folder

#start counting time
t = time.time()

import inputData


testName,scriptName,wearSubroutine	\
,abqVersion,cpus,currentCycle 		\
,totalCycles,cycleJump,hTarget 		\
,ADAPTN,ADAPTMN,dispAmp,cycleIncr 	= inputData.modelParameters()


############# CREATE MAIN FOLDER #######################

if sim ==1:
	filesManagement.createMainFolder(testName)
	filesManagement.createFolder(testName,currentCycle)
	filesManagement.createBatchFilesContactAndPreload(testName,currentCycle,scriptName,cpus,abqVersion)
	filesManagement.moveAbqFilesContactAndPreload(testName,currentCycle,scriptName)

	# run sim
	os.system('.\\runScriptBatch.bat')
	os.system('.\\runAbqContactAndPreloadBatch.bat')
	os.system('.\\odbReadBatch.bat')

	simName  = 'frettingWear'
	filesManagement.moveInitialProfile(testName,simName,currentCycle)


simNumbers = int(totalCycles/cycleJump)



############# FRETTING CYCLES #######################
ii = 0

while totalCycles >currentCycle:
	simCycle		= ii+1
	currentCycle	= int(currentCycle+cycleJump)
	print("Current wear cycle is: ", currentCycle)

	if sim == 1:
		filesManagement.createFolder(testName,currentCycle)

	if ii == 0: 
		simName  = 'frettingWear'

	else: 		
		previousCycle	= int(currentCycle-cycleJump)
		simName  		= 'frettingCycle_'+str(previousCycle)


	# move previous results for restart simulation
	if sim == 1:
		filesManagement.movePreviousResults(testName,simName,simCycle,cycleJump,currentCycle)

		#create batch files for simulation
	
		filesManagement.createBatchFilesFrettingCycle(testName,currentCycle,cpus,cycleJump,abqVersion,wearSubroutine)

		#gen files for Abq. 

		filesManagement.frettingWear(simCycle,cycleJump,currentCycle,dispAmp,cycleIncr,ADAPTN,ADAPTMN)

		# move files to folder

		filesManagement.moveAbqFilesFrettingCycle(testName,currentCycle,wearSubroutine)

		# run abq fretting cycle

		os.system('.\\runAbqFrettingCycleBatch.bat')

		# # move Results to main folder
		filesManagement.erasePreviousResults(testName,simName,simCycle,cycleJump,currentCycle)

		# erase previous results
		filesManagement.moveResults(testName,simName,simCycle,cycleJump,currentCycle)

		# erase restart files of the previous cycle (no longer needed)
		filesManagement.eraseRestartFiles(testName,simName,int(currentCycle-cycleJump),currentCycle)

		# odb read
		os.system('.\\odbReadBatch.bat')

		filesManagement.moveProfileContacStresses(testName,simName,currentCycle)


		hCritic = np.genfromtxt('hCritic.txt', dtype= float)
		hCritic = np.max(hCritic)

		# cycleJump = int(cycleJump*hTarget/hCritic)

		if currentCycle+cycleJump>totalCycles:
			cycleJump = totalCycles-currentCycle
		

		if cycleJump == 0:
			
			break



	# # read odb and extract stresses and strains


	ii += 1
#############################################
cycleJump 	=1

if sim == 1:
	simCycle		= ii+2
	currentCycle	= int(currentCycle+cycleJump)
	print("Current wear cycle is: ", currentCycle)

	
	filesManagement.createFolder(testName,currentCycle)

		
	previousCycle	= int(currentCycle-cycleJump)
	simName  		= 'frettingCycle_'+str(previousCycle)


	filesManagement.movePreviousResults(testName,simName,simCycle,cycleJump,currentCycle)

	#create batch files for simulation

	filesManagement.createBatchFilesFrettingCycle(testName,currentCycle,cpus,cycleJump,abqVersion,wearSubroutine)

	#gen files for Abq. 

	filesManagement.liftCylinder(simCycle,cycleJump,currentCycle,dispAmp,cycleIncr,ADAPTN,ADAPTMN)

	# move files to folder

	filesManagement.moveAbqFilesFrettingCycle(testName,currentCycle,wearSubroutine)

	# run abq fretting cycle

	os.system('.\\runAbqFrettingCycleBatch.bat')

	# # move Results to main folder
	filesManagement.erasePreviousResults(testName,simName,simCycle,cycleJump,currentCycle)

	filesManagement.moveResults(testName,simName,simCycle,cycleJump,currentCycle)

	# erase restart files of the previous cycle (no longer needed)
	filesManagement.eraseRestartFiles(testName,simName,previousCycle,currentCycle)

	os.system('.\\odbReadBatch.bat')

	filesManagement.moveProfileContacStresses(testName,simName,currentCycle)




	# simCycle		= ii+1
	# currentCycle	= int(currentCycle+1)

	# filesManagement.createFolder(testName,currentCycle)

	# previousCycle	= int(currentCycle-1)
	# simName  		= 'frettingCycle_'+str(previousCycle)

	# print("Lift the cylinder!", currentCycle)

	# filesManagement.createFolder(testName,currentCycle)
	# filesManagement.movePreviousResults(testName,simName,simCycle,cycleJump,currentCycle)
	# filesManagement.createBatchFilesFrettingCycle(testName,currentCycle,cpus,cycleJump,abqVersion,wearSubroutine)
	# filesManagement.liftCylinder(simCycle,cycleJump,currentCycle)
	# filesManagement.moveAbqFilesFrettingCycle(testName,currentCycle,wearSubroutine)
	# os.system('.\\runAbqFrettingCycleBatch.bat')
	# filesManagement.moveResults(testName,simName,simCycle,cycleJump,currentCycle)
	# os.system('.\\odbReadBatch.bat')
	# filesManagement.moveProfileContacStresses(testName,simName,currentCycle)

