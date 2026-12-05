@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem Mohd Tobi et al., partial slip fretting, 300 000 cycles, elastic-plastic, mesh-motion model, elements of 12.5 um. One Abaqus job per wear block, driven by main.py
rem (Python 3 with NumPy), which calls Abaqus/CAE and Abaqus/Standard. The scripts are those
rem of example 08 (plastic material), the case is set by inputData.py of this folder.
rem Replace abq2020 by the command of your Abaqus installation (abqVersion in inputData.py).
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\plastic\main.py main.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\plastic\filesManagement.py filesManagement.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\plastic\cylinderOnFlat_V6.py cylinderOnFlat_V6.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\plastic\odbCountNodes.py odbCountNodes.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\plastic\odbProfileContactStresses.py odbProfileContactStresses.py >nul
copy /y ..\..\..\..\src\umeshArchard2D.for umeshArchard2D.for >nul
python main.py
