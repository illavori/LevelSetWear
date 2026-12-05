# -*- coding: mbcs -*-
# Inigo Llavori
# Surface Technologies Research Group
# Mondragon University (Basque Country, Spain)      
# illavori@mondragon.edu

# filesManagemenet.py
# A script to manage files and folders

import sys, string, os, itertools,shutil,time
import numpy as np
# from matplotlib import pyplot as plt

def createMainFolder(testName):

	if os.path.exists('./Simulation/'+testName)  == True or os.path.exists('./Results/'+testName)  == True:
		print('Simulation folder already exist for '+ testName+'.')
		print('Click enter to overwrite. Click any other button otherwise, and then enter. ')
		x = input()

		if not x:
			# erase folder
			shutil.rmtree('./Simulation/'+testName)
			shutil.rmtree('./Results/'+testName)

			time.sleep(5)

			# create folder
			dir		= os.path.dirname(__file__)
			dirs 	= [[dir],['Simulation','Results'],[testName]]

			for item in itertools.product(*dirs):
				os.makedirs(os.path.join(*item))

			#sys.exit()

		else:
			# stop code
			sys.exit()

	else:
		# create folder
		dir		= os.path.dirname(__file__)
		
		dirs 	= [[dir],['Simulation','Results'],[testName]]

		for item in itertools.product(*dirs):
			os.makedirs(os.path.join(*item))
		#sys.exit()


def createFolder(testName,currentCycle):

	nameFolder	= 'frettingCycle_'+str(currentCycle)

	dir		= os.path.dirname(__file__)
	
	dirs 	= [[dir],['Simulation'],[testName],[nameFolder]]

	for item in itertools.product(*dirs):
		os.makedirs(os.path.join(*item))

def createBatchFilesContactAndPreload(testName,currentCycle,scriptName,cpuNumber,abqVersion):
	
	nameFolder	= 'frettingCycle_'+str(currentCycle)
	####################################################################
	# batch file to run Abq scripting
	batchFile	= open('runScript.bat','w')
	batchFile.write(abqVersion+" cae nogui=" + scriptName)
	batchFile.close()

	# batch file to run Abq scripting batch file
	batchFile = open('runScriptBatch.bat','w')
	batchFile.write('cd simulation\\'+ testName+'\\'+nameFolder+'\n')
	batchFile.write('runScript.bat')
	batchFile.close()

	####################################################################
	#batch file to run Contact and preload steps (ContactAndPreload)
	batchFile	= open('runAbqContactAndPreload.bat','w')
	batchFile.write(abqVersion+" job=frettingWear cpus="+cpuNumber+" interactive")
	batchFile.close()

	# batch file to run runAbqContactAndPreload.bat batch file
	batchFile = open('runAbqContactAndPreloadBatch.bat','w')
	batchFile.write('cd simulation\\'+ testName+'\\'+nameFolder+'\n')
	batchFile.write('runAbqContactAndPreload.bat')
	batchFile.close()	


	#batch file to run odbRead
	batchFile	= open('odbRead.bat','w')
	batchFile.write(abqVersion+" cae nogui=odbCountNodes.py")
	batchFile.close()

	# batch file to run frettingCycle.bat batch file
	batchFile = open('odbReadBatch.bat','w')
	batchFile.write('cd simulation\\'+ testName+'\\'+nameFolder+'\n')
	batchFile.write('odbRead.bat')
	batchFile.close()



def moveAbqFilesContactAndPreload(testName,currentCycle,scriptName):

	nameFolder	= 'frettingCycle_'+str(currentCycle)
	source 		= os.path.dirname(__file__)
	destination = os.path.join(source + '\\simulation\\' + testName + '\\'+nameFolder)

	shutil.copy(source+'\\'+scriptName,destination)
	shutil.copy(source+'\\data',destination)
	shutil.copy(source+'\\odbCountNodes.py',destination)

	shutil.move(source+'\\runScript.bat',destination)
	shutil.move(source+'\\runAbqContactAndPreload.bat',destination)
	shutil.move(source+'\\odbRead.bat',destination)




def movePreviousResults(testName,simName,simCycle,cycleJump,currentCycle):

	previousCycle	= int(currentCycle-cycleJump)
	# currentCycle	= int(simCycle*cycleJump)

	previousFolder	=testName+ '\\frettingCycle_'+str(previousCycle)
	currentFolder	=testName+ '\\frettingCycle_'+str(currentCycle)
	

	root 		= os.path.dirname(__file__)
	source 		= os.path.join(root + '\\simulation\\'+previousFolder)#
	destination = os.path.join(root + '\\simulation\\'+currentFolder+'\\')#

	
	shutil.copy(source+'\\'+simName+'.mdl',destination)
	shutil.copy(source+'\\'+simName+'.stt',destination)
	shutil.copy(source+'\\'+simName+'.res',destination)
	shutil.copy(source+'\\'+simName+'.prt',destination)
	shutil.copy(source+'\\'+simName+'.odb',destination)

	shutil.copy(source+'\\cylinderNodes.txt',destination)

def erasePreviousResults(testName,simName,simCycle,cycleJump,currentCycle):

	currentFolder	=testName+ '\\frettingCycle_'+str(currentCycle)

	root 		= os.path.dirname(__file__)

	source 		= os.path.join(root + '\\simulation\\'+currentFolder)

	os.remove(source+'\\'+simName+'.mdl')
	os.remove(source+'\\'+simName+'.stt')
	os.remove(source+'\\'+simName+'.res')
	os.remove(source+'\\'+simName+'.prt')
	os.remove(source+'\\'+simName+'.odb')


def eraseRestartFiles(testName,simName,previousCycle,currentCycle):

	# restart files of the previous cycle are only needed to start the
	# current one: erase them once the current job has completed
	root 		= os.path.dirname(__file__)
	current 	= os.path.join(root + '\\simulation\\'+testName+'\\frettingCycle_'+str(currentCycle))
	previous 	= os.path.join(root + '\\simulation\\'+testName+'\\frettingCycle_'+str(previousCycle))

	staFile 	= current+'\\frettingCycle_'+str(currentCycle)+'.sta'
	completed 	= False
	if os.path.exists(staFile):
		with open(staFile) as f:
			completed = 'COMPLETED SUCCESSFULLY' in f.read()

	if not completed:
		print('Restart files of cycle '+str(previousCycle)+' kept: cycle '+str(currentCycle)+' did not complete.')
		return

	for ext in ['.mdl','.stt','.res','.prt']:
		if os.path.exists(previous+'\\'+simName+ext):
			os.remove(previous+'\\'+simName+ext)



def moveAbqFilesFrettingCycle(testName,currentCycle,wearSubroutine):

	nameFolder	= 'frettingCycle_'+str(currentCycle)
	source 		= os.path.dirname(__file__)
	destination = os.path.join(source + '\\simulation\\' + testName + '\\'+nameFolder)

	shutil.move(source+'\\frettingCycle_'+str(currentCycle)+'.inp',destination)
	shutil.copy(source+'\\'+wearSubroutine+'.for',destination)
	shutil.copy(source+'\\cycleJump',destination)
	shutil.copy(source+'\\nIncr',destination)
	shutil.copy(source+'\\odbName.txt',destination)
	shutil.copy(source+'\\cycle.txt',destination)
	shutil.copy(source+'\\odbProfileContactStresses.py',destination)
	shutil.copy(source+'\\odbRead.bat',destination)
	


	# shutil.copy(source+'\\odbReadStressStrain3D.py',destination)
	# shutil.copy(source+'\\write2ODBSWT.py',destination)
	# shutil.copy(source+'\\write2ODBSWTCycles.py',destination)
	# shutil.copy(source+'\\write2ODBMiner.py',destination)
	# shutil.copy(source+'\\frettingLoop.py',destination)
	


		#cycleJump				= 1000.0

	shutil.move(source+'\\runAbqFrettingCycle.bat',destination)


def moveResults(testName,simName,simCycle,cycleJump,currentCycle):


	currentFolder	=testName+ '\\frettingCycle_'+str(currentCycle)	

	root 		= os.path.dirname(__file__)
	source 		= os.path.join(root + '\\simulation\\'+currentFolder)#
	destination = root

	shutil.copy(source+'\\hCritic.txt',destination)


def moveInitialProfile(testName,simName,currentCycle):

	nameFolder	= 'frettingCycle_'+str(currentCycle)

	root 		= os.path.dirname(__file__)
	source 		= os.path.join(root  + '\\simulation\\' + testName + '\\'+nameFolder)
	destination = os.path.join(root  + '\\Results\\' + testName)
	

	shutil.copy(source+'\\initialCylinderSurface.txt',destination)
	shutil.copy(source+'\\initialFlatSurface.txt',destination)


def moveProfileContacStresses(testName,simName,currentCycle):

	nameFolder	= 'frettingCycle_'+str(currentCycle)

	root 		= os.path.dirname(__file__)
	source 		= os.path.join(root  + '\\simulation\\' + testName + '\\'+nameFolder)
	destination = os.path.join(root  + '\\Results\\' + testName)
	

	shutil.copy(source+'\\wearCylinderSurfaceCycle_'+str(int(currentCycle))+'.txt',destination)
	shutil.copy(source+'\\wearFlatSurfaceCycle_'+str(int(currentCycle))+'.txt',destination)
	shutil.copy(source+'\\cStress_'+str(int(currentCycle))+'.txt',destination)










def createBatchFilesFrettingCycle(testName,currentCycle,cpuNumber,cycleJump,abqVersion,wearSubroutine):

	nameFolder	= 'frettingCycle_'+str(currentCycle)
	####################################################################
	#batch file to run fretting cycle
	batchFile	= open('runAbqFrettingCycle.bat','w')
	if currentCycle-cycleJump == 0:
		batchFile.write(abqVersion+" job=frettingCycle_"+\
						str(currentCycle)+\
						" user="+ wearSubroutine+" oldjob=frettingWear"+\
						" cpus="+cpuNumber+" interactive")
	else:
		batchFile.write(abqVersion+" job=frettingCycle_"+\
						str(currentCycle)+\
						" user="+ wearSubroutine+" oldjob=frettingCycle_"+\
						str(int(currentCycle-cycleJump))+\
						" cpus="+cpuNumber+" interactive")
	batchFile.close()

	# batch file to run frettingCycle.bat batch file
	batchFile = open('runAbqFrettingCycleBatch.bat','w')
	batchFile.write('cd simulation\\'+ testName+'\\'+nameFolder+'\n')
	batchFile.write('runAbqFrettingCycle.bat')
	batchFile.close()

	#batch file to run odbRead
	batchFile	= open('odbRead.bat','w')
	batchFile.write(abqVersion + " cae nogui=odbProfileContactStresses.py")
	batchFile.close()

	# batch file to run frettingCycle.bat batch file
	batchFile = open('odbReadBatch.bat','w')
	batchFile.write('cd simulation\\'+ testName+'\\'+nameFolder+'\n')
	batchFile.write('odbRead.bat')
	batchFile.close()

		
def frettingWear(simCycle,cycleJump,currentCycle,dispAmp,cycleIncr,ADAPTN,ADAPTMN):

	data	= open('cycleJump','w')
	data.write(str(cycleJump))
	data.close()

	data	= open('nIncr','w')
	data.write(str(cycleIncr))
	data.close()

	odbName 	= 'frettingCycle_'+str(currentCycle)+'.odb'

	file 			= open('odbName.txt','w')
	file.write(odbName)
	file.close()

	file 			= open('cycle.txt','w')
	file.write(str(int(currentCycle)))
	file.close()


	# currentCycle	= int(simCycle*cycleJump)
	nameInp 		= 'frettingCycle_'+str(currentCycle)+'.inp'
	file 			= open(nameInp,'w')
	#write stuff
	file.write('** ----------------------------------------------------------------'+'\n')
	file.write('** '+'\n')
	file.write('** STEP: frettingWearCycle'+'\n')
	file.write('**'+'\n')
	file.write('*restart,read,step='+str(1+simCycle)+'\n')
	file.write('**'+'\n')
	file.write('*Step, name=frettingWearCycle, nlgeom=YES, inc=1000'+'\n')
	file.write('*Static'+'\n')
	file.write('1., '+str(cycleIncr+1.)+', '+str(cycleIncr/10000.)+', 1.'+'\n')
	file.write('**'+'\n')
	file.write('** BOUNDARY CONDITIONS'+'\n')
	file.write('**'+'\n')
	file.write('** Name: CYLINDER Type: Displacement/Rotation'+'\n')
	file.write('*Boundary, amplitude=STROKE'+'\n')
	# file.write('QPOINT, 1, 1, '+str(dispAmp)+'\n')
	# file.write('QPOINT, 6, 6'+'\n')
	file.write('DISP, 1, 1, '+str(dispAmp)+'\n')
	file.write('DISP, 2, 2'+'\n')
	file.write('DISP, 6, 6'+'\n')
	file.write('**'+'\n')
	file.write('*adaptive mesh,elset=ADAPTE,freq=1,mesh=1'+'\n')
	file.write('*adaptive mesh,elset=ADAPTME,freq=1,mesh=1'+'\n')
	file.write('*adaptive mesh constraint, '+'\n')
	file.write('type=velocity,user'+'\n')
	file.write('ADAPTN,1, ,'+str(ADAPTN)+'\n')
	file.write('ADAPTMN,1, ,'+str(ADAPTMN)+'\n')
	file.write('**'+'\n')
	file.write('** OUTPUT REQUESTS'+'\n')
	file.write('**'+'\n')
	file.write('*Restart, write, frequency='+str(cycleIncr+1.)+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-1'+'\n')
	file.write('**'+'\n')
	file.write('*Output, field, frequency=10'+'\n')
	file.write('*Node Output'+'\n')
	file.write('CF, RF, U'+'\n')
	file.write('*Element Output, directions=YES'+'\n')
	file.write('LE, EE, E, S, PE, PEEQ, COORD'+'\n')
	file.write('*Contact Output'+'\n')
	file.write('CDISP, CDSTRESS, CFORCE, CNAREA, CSTATUS, CSTRESS'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-2'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=ADAPTN'+'\n')
	file.write('U, COORD'+'\n')
	file.write('*Contact Output, nset=ADAPTN'+'\n')
	file.write('CDISP, CSTRESS'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-3'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=QPOINT'+'\n')
	file.write('RF,'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-3'+'\n')
	file.write('**'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=ADAPTMN'+'\n')
	file.write('U, COORD'+'\n')
	file.write('*Contact Output, nset=ADAPTMN'+'\n')
	file.write('CDISP, CSTRESS'+'\n')
	file.write('** HISTORY OUTPUT: H-Output-1'+'\n')
	file.write('**'+'\n')
	file.write('*Output, history, variable=PRESELECT'+'\n')
	file.write('*End Step'+'\n')
	file.close()

 
def liftCylinder(simCycle,cycleJump,currentCycle,dispAmp,cycleIncr,ADAPTN,ADAPTMN):

	data	= open('cycleJump','w')
	data.write(str(cycleJump))
	data.close()

	data	= open('nIncr','w')
	data.write(str(cycleIncr))
	data.close()

	odbName 	= 'frettingCycle_'+str(currentCycle)+'.odb'

	file 			= open('odbName.txt','w')
	file.write(odbName)
	file.close()

	file 			= open('cycle.txt','w')
	file.write(str(int(currentCycle)))
	file.close()



	# currentCycle	= int(simCycle*cycleJump)
	nameInp 		= 'frettingCycle_'+str(currentCycle)+'.inp'
	file 			= open(nameInp,'w')

	file.write('** ----------------------------------------------------------------'+'\n')
	file.write('** '+'\n')
	file.write('** STEP: liftCylinder'+'\n')
	file.write('**'+'\n')
	file.write('*restart,read,step='+str(1+simCycle)+'\n')
	file.write('** '+'\n')
	file.write('*Step, name=frettingWearCycle, nlgeom=YES, inc=1000'+'\n')
	file.write('*Static'+'\n')
	file.write('0.1, 1., 1e-05, 0.1'+'\n')
	file.write('**'+'\n')
	file.write('** BOUNDARY CONDITIONS'+'\n')
	file.write('**'+'\n')
	file.write('** Name: CYLINDER Type: Displacement/Rotation'+'\n')
	file.write('*Boundary, op=NEW'+'\n')
	file.write('QPOINT, 1, 1, 0.'+'\n')
	file.write('QPOINT, 2, 2, 1.'+'\n')
	file.write('QPOINT, 6, 6'+'\n')
	file.write('** Name: FLAT Type: Displacement/Rotation'+'\n')
	file.write('*Boundary, op=NEW'+'\n')
	file.write('DISP, 1, 1'+'\n')
	file.write('DISP, 2, 2'+'\n')
	file.write('DISP, 6, 6'+'\n')
	file.write('**'+'\n')
	file.write('**'+'\n')
	file.write('*adaptive mesh,elset=ADAPTE,freq=1,mesh=1'+'\n')
	file.write('*adaptive mesh,elset=ADAPTME,freq=1,mesh=1'+'\n')
	file.write('*adaptive mesh constraint, '+'\n')
	file.write('type=velocity,user'+'\n')
	file.write('ADAPTN,1, ,'+str(ADAPTN)+'\n')
	file.write('ADAPTMN,1, ,'+str(ADAPTMN)+'\n')
	file.write('**'+'\n')
	file.write('** OUTPUT REQUESTS'+'\n')
	file.write('**'+'\n')
	file.write('*Restart, write, frequency=1'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-1'+'\n')
	file.write('**'+'\n')
	file.write('*Output, field, frequency=10'+'\n')
	file.write('*Node Output'+'\n')
	file.write('CF, RF, U'+'\n')
	file.write('*Element Output, directions=YES'+'\n')
	file.write('LE, EE, E, S, PE, PEEQ, COORD'+'\n')
	file.write('*Contact Output'+'\n')
	file.write('CDISP, CDSTRESS, CFORCE, CNAREA, CSTATUS, CSTRESS'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-2'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=ADAPTN'+'\n')
	file.write('U, COORD'+'\n')
	file.write('*Contact Output, nset=ADAPTN'+'\n')
	file.write('CDISP, CSTRESS'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-3'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=QPOINT'+'\n')
	file.write('RF,'+'\n')
	file.write('**'+'\n')
	file.write('** FIELD OUTPUT: F-Output-3'+'\n')
	file.write('**'+'\n')
	file.write('**'+'\n')
	file.write('*Node Output, nset=ADAPTMN'+'\n')
	file.write('U, COORD'+'\n')
	file.write('*Contact Output, nset=ADAPTMN'+'\n')
	file.write('CDISP, CSTRESS'+'\n')
	file.write('** HISTORY OUTPUT: H-Output-1'+'\n')
	file.write('**'+'\n')
	file.write('*Output, history, variable=PRESELECT'+'\n')
	file.write('*End Step'+'\n')
	file.close()
