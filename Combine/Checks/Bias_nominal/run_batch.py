"""Generate one new batch and apply the preselected interval fallback policy."""
import csv
import math
from pathlib import Path
import shlex
import subprocess
import ROOT
from interval_checks import EMPTY, INDEX, envelope, floating_grid, merge_family, pull, read_family, read_singles, valid

ROOT.gROOT.SetBatch(True)
fallback=["--cminFallbackAlgo","Minuit2,Migrad,2:0.1"]

def run(command, directory):
    print("RUN:", shlex.join(map(str,command)), flush=True)
    subprocess.run(command,cwd=directory,check=True)

def options(command, **settings):
    args=list(command)
    for k,v in settings.items():
        args[args.index(k)+1]=str(v)
    return args

def write_toy(source,number,path):
    f=ROOT.TFile.Open(str(path),"CREATE")
    f.mkdir("toys").cd()
    toy=source.Get(f"toys/toy_{number}")
    if not toy:
        raise RuntimeError(f"Missing toy {number}")
    toy.Write("toy_1")
    f.Close()

def output(directory, label):
    path,=directory.glob(f"higgsCombine_{label}.MultiDimFit.*.root")
    return path

def scan_parameters(center,density,half):
    at=round((center+20)*density)
    hi=40*density
    return ["--points",str(hi+1),"--alignEdges","1","--firstPoint",str(max(at-half,0)),
            "--lastPoint",str(min(at+half,hi))]

def recover(job, source, number, baseline, template, nstates):
    job.mkdir()
    toy_path=job/"input.root"
    write_toy(source,number,toy_path)
    base=options(template,**{"--algo":"grid","--toysFile":toy_path,"-t":1,"-n":"_grid"})
    r=baseline[0]
    if math.isfinite(r):
        floating=job/"floating"
        floating.mkdir()
        run(base+scan_parameters(r,16,16)+fallback,floating)
        result=floating_grid(floating,baseline)
        if valid(result):
            return "floating grid",result
    center=r if math.isfinite(r) else 1.
    grid_args=scan_parameters(center,8,10 if math.isfinite(r) else 15)
    def branches(strategy):
        folder=job/f"branches_strategy{strategy}"
        folder.mkdir()
        for state in range(nstates):
            args=options(base,**{"-n":f"_state{state}","--cminDefaultMinimizerStrategy":strategy})
            args[args.index("--setParameters")+1]+=f",{INDEX}={state}"
            args[args.index("--freezeParameters")+1]+=f",{INDEX}"
            run(args+grid_args+fallback+["--saveNLL","--forceRecreateNLL","--X-rtd","SETPARAMETERS_AFTER_NLL"],folder)
        return [read_family(folder,state) for state in range(nstates)]
    fitted=branches(1)
    result=envelope(fitted)
    if not valid(result):
        result=envelope([merge_family(a,b) for a,b in zip(fitted,branches(2))])
    return ("fixed-index envelope",result) if valid(result) else ("failed",baseline)

def recover_batch(toys, fit, template, nstates, ntoys, folder):
    """Keep baseline and recovered values separately. Never regenerate data."""
    folder.mkdir()
    original = read_singles(fit)
    if not set(original).issubset(range(1, ntoys + 1)):
        raise ValueError("Unexpected Combine iToy numbering")
    template = list(template)
    for flag in ("-d", "--toysFile"):
        j = template.index(flag) + 1
        template[j] = str(Path(template[j]).resolve())
    retry = {}
    if any(not valid(original.get(i, EMPTY)) for i in range(1, ntoys + 1)):
        second = folder / "retry"
        second.mkdir()
        cmd = options(template, **{"-n": "_retry"})
        run(cmd + ["--maxFailedSteps", "12"] + fallback, second)
        retry = read_singles(output(second, "retry"))
    source = ROOT.TFile.Open(str(toys))
    results = {}
    with (folder / "result.csv").open("w") as f:
        out = csv.writer(f)
        out.writerow(("toy", "baseline_r", "baseline_lo", "baseline_hi", "baseline_index",
                      "baseline_pull", "source", "rhat", "lo68", "hi68", "index", "pull"))
        for i in range(1, ntoys + 1):
            old, second = original.get(i, EMPTY), retry.get(i, EMPTY)
            if valid(old):
                stage, point = "baseline", old
            elif valid(second):
                stage, point = "retry", second
            else:
                stage, point = recover(folder / f"toy{i:02d}", source, i, old, template, nstates)
            out.writerow((i, *old, pull(old), stage, *point, pull(point)))
            best, lo, hi, index = point
            results[i] = dict(best=best, low=lo, high=hi, fit_index=index) if math.isfinite(best) else {}
    source.Close()
    return results
