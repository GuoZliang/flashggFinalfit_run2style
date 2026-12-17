"""Compatibility entry point for the six-category study."""
from pathlib import Path
import runpy
import sys

if __name__ == "__main__":
    script = Path(__file__).resolve().parent / "Checks/Bias_nominal" / Path(__file__).name
    sys.path.insert(0, str(script.parent))
    runpy.run_path(str(script), run_name="__main__")
