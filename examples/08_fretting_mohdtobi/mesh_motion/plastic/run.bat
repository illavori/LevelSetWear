@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem Mohd Tobi et al., partial slip fretting, 300 000 cycles in 100 wear blocks, mesh-motion model, elastic-plastic. One Abaqus job per wear block, driven by main.py (Python 3 with NumPy), which calls Abaqus/CAE and Abaqus/Standard.
rem Replace abq2020 by the command of your Abaqus installation (abqVersion in inputData.py).
copy /y ..\..\..\..\src\umeshArchard2D.for umeshArchard2D.for
python main.py
rem Results, Fig. 20 (see ..\..\extractTobi.py)
