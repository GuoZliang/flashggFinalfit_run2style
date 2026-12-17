# Config file: options for signal fitting
import os
backgroundScriptCfg = {

  # Setup
  # 'inputWS':'PATH_TO_INPUTS/workspaces/data/allData_2022preEE.root', # location of 'allData.root' file

  'inputWS':os.getenv('ROOT_IO') + '/tuples/split_tuples/VBF/ws/allData_combined.root', # location of 'allData.root' file
#  'inputWS':'$ROOT_IO//tuples/split_tuples/VBF/ws/allData_combined.root', # location of 'allData.root' file

  'cats':'VBFcat1,VBFcat2,VBFcat3,VBFcat4,VBFcat5',
  'catOffset':0, # add offset to category numbers (useful for categories from different allData.root files)
  'ext':'tutorial', # extension to add to output directory
  'year':'combined', # Use combined when merging all years in category (for plots)
  'nBinsPerGeV':4, #number of bins used in the fitting

  # transfer2 (per-category empirical correction) order control
  'transfer2Order':2, # default number of transfer2 parameters for every category
  'transfer2OrderMap':'', # per-category override, e.g. 'VBFcat1:2,VBFcat2:3'

  # transfer2 sum rule (see config_tutorial.py).  Only the families listed in
  # fTest.cpp::sumRuleSupportedFamily are affected; the VBF families are not,
  # so this is a no-op there and is switched off explicitly for clarity.
  'sumRule':False,
  'sumRuleGroups':'VBF',
  'sumRuleWeights':'equal',

  # Job submission options
  'batch':'local', # [condor,SGE,IC,local]
  'queue':'espresso' # for condor e.g. microcentury

}
