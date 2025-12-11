A mostly rewritten from scratch version of IdrAgra.

The main changes include:
- The fortran code becoming a .DLL called from python
- Cropcoeff being fully integrated within the main code (phenology is now updated daily)

Overview of the project's structure (outdated): https://xmind.ai/share/37DHi2z5?xid=KiUwkTTW

--------------------------------------------------------------------------------------------
Currently relies on pixi to deal with dependencies neededed for compilation.
Collaborators are required to:
  1. install pixi (https://pixi.sh/latest/installation/)
  2. run these command lines from their local copy of the repo:
      - "pixi install"
      - "pixi update"

This should create a .pixi folder in your local copy of the repo.
Compilation can now be achieved through:
      "make everything"
This will generate the IdrAgraRunner.exe file.
This file can be moved around to any folder contaning input data for idragra v3.
(NOTE: currently adding "pixi run" before "make" commands will result in an error; however a pixi installation is still required for the "make everything" and "make bundle" commands, since the makefile includes pixi calls for python-related parts)

One can also run the program without generating the .exe:
  1. optionally clean the old idragra version: "pixi run make cleanobj" and "pixi run make cleandll"
  2. "pixi run make dll" generates the idragra.dll dependency
  3. "pixi run python ./src/python/parent.py" will run the model using input data found in your repo folder.
--------------------------------------------------------------------------------------------
