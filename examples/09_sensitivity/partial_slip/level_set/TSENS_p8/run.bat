@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem Mohd Tobi et al., partial slip fretting, 300 000 cycles, elastic-plastic, level set model, 8x8 integration points
rem Replace abq2020 by the command of your Abaqus installation.
call abq2020 job=TSENS_p8 user=..\..\..\..\src\uelWearLS.for cpus=1 interactive ask_delete=OFF
