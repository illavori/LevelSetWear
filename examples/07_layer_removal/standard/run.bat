@echo off
rem LevelSetWear, written by Inigo Llavori. If you use it, please cite
rem   I. Llavori, Wear simulation on a fixed mesh with level sets
rem   and immersed frictional contact,
rem   submitted for publication. Mondragon Unibertsitatea.
rem   https://github.com/illavori/LevelSetWear       BSD 3-Clause
rem Material removal after a plastic contact, reference, CPE4, rows removed with *MODEL CHANGE
rem Replace abq2020 by the command of your Abaqus installation.
call abq2020 job=cr10_ref_ax cpus=1 interactive ask_delete=OFF
rem Fields of the last frame of every step (Abaqus Python), cr10_ref_ax.json
call abq2020 python ..\odbContact.py cr10_ref_ax UNLOAD,AX0
