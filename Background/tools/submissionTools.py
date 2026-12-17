import os
import glob
import re
from commonObjects import *

def run(cmd):
  print("%s\n\n"%cmd)
  if os.system(cmd):
    raise RuntimeError("Job failed: %s" % cmd)

def groupOfCategory(cat):
  return "VBF" if "vbf" in cat.lower() else "ggH"

def makeJobSpecs(_opts):
  """List of (label, category-argument, catOffset, groupName) job specs.

  In group mode every group (ggH / VBF) is processed by a single fTest job
  containing all its categories.  fTest then builds one envelope per group
  with a single shared pdf index and shared public parameters, and writes it
  to CMS-HGG_multipdf_<group>.root.  The per-category copies are still
  produced by fTest itself.
  """
  cats = _opts['cats'].split(",")
  if not _opts.get('groupMode', False):
    return [(c, c, _opts['catOffset']+cidx, None) for cidx,c in enumerate(cats)]
  order, groups = [], {}
  for cidx,c in enumerate(cats):
    g = groupOfCategory(c)
    if g not in groups:
      groups[g] = []
      order.append(g)
    groups[g].append(c)
  return [(g, ",".join(groups[g]), _opts['catOffset'], g) for g in order]

def fTestCommand(_opts, catArg, catOffset, groupName):
  _cmd = "%s/runBackgroundScripts.sh -i %s -p %s -f %s --ext %s --catOffset %g --nBinsPerGeV %g --intLumi %s --year %s --batch %s --queue %s --sigFile %s --isData --fTestOnly"%(
      bwd__,_opts['dataFile'],_opts['procs'],catArg,_opts['ext'],catOffset,
      _opts['nBinsPerGeV'],_opts['lumi'],_opts['year'],_opts['batch'],
      _opts['queue'],_opts['signalFitWSFile'])
  if _opts.get('fitForToy', False):
    _cmd += " --fitForToy"
  if _opts.get('transfer2Order', None) is not None:
    _cmd += " --transfer2Order %s"%_opts['transfer2Order']
  if _opts.get('transfer2OrderMap', None) not in (None, ''):
    _cmd += " --transfer2OrderMap %s"%_opts['transfer2OrderMap']
  if _opts.get('sumRule', None) is not None:
    _cmd += " --sumRule %s"%int(bool(_opts['sumRule']))
  if _opts.get('sumRuleGroups', None) not in (None, ''):
    _cmd += " --sumRuleGroups %s"%_opts['sumRuleGroups']
  if _opts.get('sumRuleWeights', None) not in (None, ''):
    _cmd += " --sumRuleWeights %s"%_opts['sumRuleWeights']
  if _opts.get('floatPublicCore', None):
    _cmd += " --floatPublicCore"
  if _opts.get('perCatFamilies', None):
    _cmd += " --perCatFamilies"
  if _opts.get('publicT2', None):
    _cmd += " --publicT2"
    if _opts.get('publicT2Order', None) is not None:
      _cmd += " --publicT2Order %s"%_opts['publicT2Order']
    if _opts.get('publicT2Leading', None) is not None:
      _cmd += " --publicT2Leading %s"%_opts['publicT2Leading']
    if _opts.get('publicT2Mask', None):
      _cmd += " --publicT2Mask %s"%_opts['publicT2Mask']
  if groupName is not None:
    _cmd += " --groupName %s"%groupName
  return _cmd

def writePreamble(_file):
  _file.write("#!/bin/bash\n")
  _file.write("ulimit -s unlimited\n")
  _file.write("set -e\n")
  _file.write("cd %s/src\n"%os.environ['CMSSW_BASE'])
  _file.write("export SCRAM_ARCH=%s\n"%os.environ['SCRAM_ARCH'])
  _file.write("source /cvmfs/cms.cern.ch/cmsset_default.sh\n")
  _file.write("eval `scramv1 runtime -sh`\n")
  _file.write("cd %s\n"%bwd__)
  _file.write("export PYTHONPATH=$PYTHONPATH:%s/tools:%s/tools\n\n"%(cwd__,bwd__))

def writeCondorSub(_file,_exec,_queue,_nJobs,_jobOpts,doHoldOnFailure=True,doPeriodicRetry=True):
  _file.write("executable = %s.sh\n"%_exec)
  _file.write("arguments  = $(ProcId)\n")
  _file.write("output     = %s.$(ClusterId).$(ProcId).out\n"%_exec)
  _file.write("error      = %s.$(ClusterId).$(ProcId).err\n\n"%_exec)
  if _jobOpts != '':
    _file.write("# User specified job options\n")
    for jo in _jobOpts.split(":"): _file.write("%s\n"%jo)
    _file.write("\n")
  if doHoldOnFailure:
    _file.write("# Send the job to Held state on failure\n")
    _file.write("on_exit_hold = (ExitBySignal == True) || (ExitCode != 0)\n\n")
  if doPeriodicRetry:
    _file.write("# Periodically retry the jobs every 10 minutes, up to a maximum of 5 retries.\n")
    _file.write("periodic_release =  (NumJobStarts < 3) && ((CurrentTime - EnteredCurrentStatus) > 600)\n\n")
  _file.write("+JobFlavour = \"%s\"\n"%_queue)
  _file.write("queue %g"%_nJobs)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
def writeSubFiles(_opts):
  # Make directory to store sub files
  if not os.path.isdir("%s/outdir_%s"%(bwd__,_opts['ext'])): os.system("mkdir %s/outdir_%s"%(bwd__,_opts['ext']))
  if not os.path.isdir("%s/outdir_%s/%s"%(bwd__,_opts['ext'],_opts['mode'])): os.system("mkdir %s/outdir_%s/%s"%(bwd__,_opts['ext'],_opts['mode']))
  if not os.path.isdir("%s/outdir_%s/%s/jobs"%(bwd__,_opts['ext'],_opts['mode'])): os.system("mkdir %s/outdir_%s/%s/jobs"%(bwd__,_opts['ext'],_opts['mode']))

  _jobdir = "%s/outdir_%s/%s/jobs"%(bwd__,_opts['ext'],_opts['mode'])
  # Remove current job files
  if len(glob.glob("%s/*"%_jobdir)): os.system("rm %s/*"%_jobdir)

  # CONDOR
  if _opts['batch'] == "condor":
    _executable = "condor_%s_%s"%(_opts['mode'],_opts['ext'])
    _f = open("%s/%s.sh"%(_jobdir,_executable),"w") # single .sh script split into separate jobs
    writePreamble(_f)

    # For looping over categories (or groups, with --groupMode)
    if( _opts['mode'] == "fTestParallel" ):
      specs = makeJobSpecs(_opts)
      for cidx,(label,catArg,catOffset,groupName) in enumerate(specs):
        _f.write("if [ $1 -eq %g ]; then\n"%cidx)
        _cmd = fTestCommand(_opts, catArg, catOffset, groupName)
        print("Command: \n")
        print(_cmd)
        print()
        _f.write("  %s\n"%_cmd)
        _f.write("fi\n")

    # Close .sh file
    _f.close()
    os.system("chmod 775 %s/%s.sh"%(_jobdir,_executable))

    # Condor submission file
    _fsub = open("%s/%s.sub"%(_jobdir,_executable),"w")
    if( _opts['mode'] == "fTestParallel" ): writeCondorSub(_fsub,_executable,_opts['queue'],len(makeJobSpecs(_opts)),_opts['jobOpts'])
    _fsub.close()

  # SGE...
  if (_opts['batch'] == "IC")|(_opts['batch'] == "SGE")|(_opts['batch'] == "local" ):
    _executable = "sub_%s_%s"%(_opts['mode'],_opts['ext'])

    # Write details depending on mode

    # For separate submission file per category (or group)
    if _opts['mode'] == "fTestParallel":
      for label,catArg,catOffset,groupName in makeJobSpecs(_opts):
        _f = open("%s/%s_%s.sh"%(_jobdir,_executable,label),"w")
        writePreamble(_f)
        _cmd = fTestCommand(_opts, catArg, catOffset, groupName)
        print("Command: \n")
        print(_cmd)
        print()
        _f.write("%s\n"%_cmd)
        _f.close()
        os.system("chmod 775 %s/%s_%s.sh"%(_jobdir,_executable,label))

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Function for submitting files to batch system
def submitFiles(_opts):
  _jobdir = "%s/outdir_%s/%s/jobs"%(bwd__,_opts['ext'],_opts['mode'])
  # CONDOR
  if _opts['batch'] == "condor":
    _executable = "condor_%s_%s"%(_opts['mode'],_opts['ext'])
    if os.environ['PWD'].startswith("/eos"):
      cmdLine = "cd %s; condor_submit -spool %s.sub; cd %s"%(_jobdir,_executable,bwd__)
    else:
      cmdLine = "cd %s; condor_submit %s.sub; cd %s"%(_jobdir,_executable,bwd__)
    run(cmdLine)
    print("  --> Finished submitting files")

  # SGE
  elif _opts['batch'] in ['IC','SGE']:
    _executable = "sub_%s_%s"%(_opts['mode'],_opts['ext'])

    # Extract job opts
    jobOptsStr = _opts['jobOpts']

    # Separate submission per category
    if( _opts['mode'] == "fTestParallel" ):
      for label,catArg,catOffset,groupName in makeJobSpecs(_opts):
        _subfile = "%s/%s_%s"%(_jobdir,_executable,label)
        cmdLine = "qsub -q hep.q %s -o %s.log -e %s.err %s.sh"%(jobOptsStr,_subfile,_subfile,_subfile)
        run(cmdLine)
    print("  --> Finished submitting files")

  # Running locally
  elif _opts['batch'] == 'local':
    _executable = "sub_%s_%s"%(_opts['mode'],_opts['ext'])

    # Separate submission per category
    if( _opts['mode'] == "fTestParallel" ):
      for label,catArg,catOffset,groupName in makeJobSpecs(_opts):
        _subfile = "%s/%s_%s"%(_jobdir,_executable,label)
        cmdLine = "bash %s.sh"%_subfile
        run(cmdLine)
    print("  --> Finished running files")
