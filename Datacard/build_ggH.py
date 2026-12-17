"""Run the original yields and grouped card chain in an isolated work directory."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

source = Path(__file__).resolve().parent
work = Path(os.environ["WORK"]).resolve()
if work.is_relative_to(source.parent):
    raise SystemExit("Choose WORK outside the repository")
signal = work / "ws_GG2H"
if not signal.is_dir():
    raise SystemExit("Run bash prepare.sh signal first")
dest = work / "Datacard"
dest.mkdir(exist_ok=True)
with tempfile.TemporaryDirectory(dir=dest) as tmp:
    wd = Path(tmp)
    for name in ("RunYields.py", "makeYields.py", "makeDatacard.py", "generate_datacards.py",
                 "systematics.py", "tools", "theory_uncertainties"):
        (wd / name).symlink_to(source / name)
    env = dict(os.environ, FINALFIT_DATACARD_DIR=str(wd))
    code = ("import generate_datacards as g,sys; "
            "g.run_combined_datacard(['ggHcat'+str(i) for i in range(1,7)],'ggH',sys.argv[1])")
    subprocess.run([sys.executable, "-c", code, str(signal)], cwd=wd, env=env, check=True)
    card = wd / "Datacard_tutorial_ggH.txt"
    rows = [line.split() for line in card.read_text().splitlines()]
    for i in range(1, 7):
        cat = f"ggHcat{i}"
        if not (wd / "yields_tutorial" / (cat + ".pkl")).is_file():
            raise ValueError(f"Missing yields for {cat}")
        if {r[1] for r in rows if r[:1] == ["shapes"] and r[2] == cat} != {
                "bkg_mass", "data_obs", "ggH_combined_hgg"}:
            raise ValueError(f"Incomplete shape table for {cat}")
    if rows.count(["pdfindex_ggH_13TeV", "discrete"]) != 1:
        raise ValueError("Expected a single shared ggH pdf index")
    shutil.copy2(wd / "Datacard_tutorial_ggH.pkl", dest)
    card.replace(dest / card.name)
print(dest / card.name)
