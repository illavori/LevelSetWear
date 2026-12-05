@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem Plasticity of U1 against CPE4, one element, homogeneous non-proportional cyclic strain path
rem Replace abq2020 by the command of your Abaqus installation.
call abq2020 job=point_uel user=..\..\..\src\uelWearLS.for cpus=1 interactive ask_delete=OFF
call abq2020 job=point_cpe4 cpus=1 interactive ask_delete=OFF
rem Comparison (Abaqus Python and Python 3): cd .. and python compareCPE4.py
