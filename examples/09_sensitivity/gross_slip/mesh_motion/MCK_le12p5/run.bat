@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem McColl et al., gross slip fretting, 18 000 cycles, mesh-motion model, elements of 12.5 um. One Abaqus job per wear block, driven by main.py
rem (Python 3 with NumPy), which calls Abaqus/CAE and Abaqus/Standard. The scripts are those
rem of example 08 (elastic material), the case is set by inputData.py of this folder.
rem Replace abq2020 by the command of your Abaqus installation (abqVersion in inputData.py).
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\elastic\main.py main.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\elastic\filesManagement.py filesManagement.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\elastic\cylinderOnFlat_V6.py cylinderOnFlat_V6.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\elastic\odbCountNodes.py odbCountNodes.py >nul
copy /y ..\..\..\08_fretting_mohdtobi\mesh_motion\elastic\odbProfileContactStresses.py odbProfileContactStresses.py >nul
copy /y ..\..\..\..\src\umeshArchard2D.for umeshArchard2D.for >nul
python main.py
