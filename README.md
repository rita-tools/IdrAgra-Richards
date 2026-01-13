A mostly rewritten from scratch version of IdrAgra.

The main changes include:
- The fortran code becoming a .DLL called from python
- Cropcoeff being fully integrated within the main code (phenology is now updated daily)
- Soil structure being more flexible (Each cell can have different thickness and number of layers)

Overview of the project's structure (outdated): https://xmind.ai/share/37DHi2z5?xid=KiUwkTTW

--------------------------------------------------------------------------------------------
**Compiling**

Currently relies on pixi to deal with dependencies neededed for compilation.\
Collaborators are required to:
  1. install pixi (https://pixi.sh/latest/installation/)
  2. run these command lines from their local copy of the repo:
      - `pixi install`
      - `pixi update`

This should create a .pixi folder in your local copy of the repo.\
Compilation can now be achieved through:\
      `make everything`
This will generate the IdrAgraRunner.exe file.\
This file can be moved around to any folder contaning input data for idragra v3.

One can also run the program without generating the .exe:
  1. optionally clean the old idragra version using `make cleanobj` and `make cleandll`
  2. `make dll` generates the idragra.dll dependency
  3. `pixi run python ./src/python/parent.py` will run the model using input data found in your repo folder.

(NOTE: currently adding `pixi run` before `make ...` commands will result in an error; however a pixi installation is still required for the `make everything` and `make bundle` commands, since the makefile includes pixi calls for python-related parts)

--------------------------------------------------------------------------------------------
**Debugging**

The debugging setup is somewhat complicated due to having to go through both python and fortran scripts.

Before attempting debugging make sure to have the idragra.dll compiled with debug-friendly flags:
  1. `make cleanall` (or: `make cleanobj` + `make cleandll`)
  2. `make dll debug=1`

Currently the debugger is idragra-focused: it will go straight from parent.py to idragra.py without launching other processes (e.g. modflow, logger).\
Breakpoints can be set through the vscode interface (i.e. red dots) for .py files, while they must be manually typed in launch.json for .f90 files.\
The debugger can be launched on Visual Studio Code's "Run and Debug" tab.
  1. From the dropdown menu, select and launch "IdrAgra: Python + Fortran (One click + pick PID)
  2. The terminal should open in the bottom of the screen. Wait for the program to print the PID there.
  3. You will be prompted to attach a process. Type the shown PID on the bar to find the correct python.exe process and attach it.\
    - You might need to hit the "refresh" button after typing the PID to make the process show up.\
    - The program will give you some time to complete the attach process. The timer can be modified in launch.json ("IDRAGRA_DBG_WAIT").
  4. After the timer expires, if the program has been correctly attached, the debugger will run, pausing at previously defined breakpoints.\
    - After attaching the process your terminal probably switched to a different console - you can swtich back to the main idragra console on the rightmost side of the terminal.
