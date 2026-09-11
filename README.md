A mostly rewritten from scratch version of IdrAgra.

The main changes include:
- The fortran code becoming a .DLL called from python
- Cropcoeff being fully integrated within the main code (phenology is now updated daily)
- Soil structure being more flexible (Each cell can have different thickness and number of layers)

Overview of the project's structure (outdated): https://xmind.ai/share/37DHi2z5?xid=KiUwkTTW

--------------------------------------------------------------------------------------------
**Compiling**

The compilation workflow was only tested on a 64-bit Windows build using the MSYS2 MinGW64 toolchain, which is recommended. \
It should nevertheless be possible to build from different toolchains as long as GNU Make, GCC, GFortran, and Git are installed.

Compilation can be achieved through one of these commands:
- `make standalone`
    - Builds the fortran-only IdrAgra_v3_standalone.exe.
    - This file can be moved to any folder containing input data for IdrAgra v3 and run to begin a normal IdrAgra simulation.
- `make dll`
    - This builds the idragra.dll file which can be then called by independent scripts.
    - It makes it possible to run a MODFLOW-coupled simulation running the `./src/python/parent.py` script (which depends on the DLL), provided all of its dependencies are installed.
- `make package` - NOTE: requires Pixi
    - Builds IdrAgra_v3_coupled.exe based on fortran as well as python code. 
    - It supports launching MODFLOW-coupled simulations using the `use_modflow_sim = T` flag, but otherwise behaves the same as the standalone.
    - It includes in itself all of the dependencies needed to run MODFLOW, making it quite heavy (~200MB), but allowing it to run without installing Python, Pixi, or the Python dependencies.

Collaborators wanting to interact with the MODFLOW coupling are required to:
  1. install Pixi (https://pixi.sh/latest/installation/);
  2. run the `pixi install` command from their local copy of the repo.

This should create a .pixi folder in the local copy of the repo, which acts as a virtual environment allowing:
- `make package` to correctly generate the coupled exe;
- launching `./src/python/parent.py` through `pixi run python ./src/python/parent.py` without installing its dependencies manually.

--------------------------------------------------------------------------------------------
**Debugging**

Debugging the standalone exe is straightforward and can be done by launching `IdrAgra: Launch gdb (standalone exe)`

The debugging setup is more complicated for coupled builds due to having to go through both python and fortran scripts.

Before attempting DLL debugging, make sure to have the idragra.dll compiled with debug-friendly flags:
  1. `make cleanall`
  2. `make dll debug`

Currently the debugger is IdrAgra-focused: it will go straight from parent.py to idragra.py without launching other processes (e.g. modflow, logger).\
Breakpoints can be set through the vscode interface (i.e. red dots) for .py files, while they must be manually typed in launch.json for .f90 files.\
The debugger can be launched on Visual Studio Code's "Run and Debug" tab.
  1. From the dropdown menu, select and launch "IdrAgra: Python + Fortran (One click + pick PID)
  2. The terminal should open in the bottom of the screen. Wait for the program to print the PID there.
  3. You will be prompted to attach a process. Type the shown PID on the bar to find the correct python.exe process and attach it.\
    - You might need to hit the "refresh" button after typing the PID to make the process show up.\
    - The program will give you some time to complete the attach process. The timer can be modified in launch.json ("IDRAGRA_DBG_WAIT").
  4. After the timer expires, if the program has been correctly attached, the debugger will run, pausing at previously defined breakpoints.\
    - After attaching the process your terminal probably switched to a different console - you can swtich back to the main IdrAgra console on the rightmost side of the terminal.
