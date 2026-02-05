from pathlib import Path
import os, sys, runpy

repo_root = Path(__file__).resolve().parents[1]   # .../IdrAgra_v3

# imports must come from the repo
sys.path.insert(0, str(repo_root / "src" / "python"))
sys.path.insert(0, str(repo_root / "src"))

# choose run/data root (defaults to repo root)
data_root = Path(os.environ.get("IDRAGRA_DATA_ROOT", str(repo_root))).resolve()
os.chdir(data_root)

runpy.run_path(str(repo_root / "src" / "python" / "parent.py"), run_name="__main__")