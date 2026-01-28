from pathlib import Path
import os, sys, runpy

root = Path(__file__).resolve().parents[1]  # .../IdrAgra_v3

# Force CWD (fixes your original problem)
os.chdir(root)

# Make imports work the same way as when running parent.py directly
# Adjust these if your package layout differs.
sys.path.insert(0, str(root / "src" / "python"))  # so "common" resolves
sys.path.insert(0, str(root / "src"))             # optional, sometimes useful

runpy.run_path(str(root / "src" / "python" / "parent.py"), run_name="__main__")