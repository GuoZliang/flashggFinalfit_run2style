# Config file: options for signal fitting
#
# SCHEME A  --  Run-2 style envelope: THREE members with group-wide PUBLIC
# parameters, i.e. the same RooRealVar objects are shared by all categories of
# the group and fitted simultaneously to all of them:
#
#   2Exp_pub_cheb          f, a1, a2            (public)   + per-cat t2 (order 2)
#   DYTheoryPub_cheb_t2_t1 theory shape          (no params) + transfer1 (public)
#                                                + per-cat t2
#   mBW_pub_cheb           alpha1..3            (public)   + per-cat t2
#
# Used by Background.sh / Background_toy.sh together with
# RunBackgroundScripts.py --groupMode.  See Combine/Checks/Bias_nominal for B and E.
import os

backgroundScriptCfg = {

  # Setup
  # 'inputWS':'PATH_TO_INPUTS/workspaces/data/allData_2022preEE.root', # location of 'allData.root' file
  'inputWS':os.getenv('ROOT_IO') + '/tuples/split_tuples/ggH/ws/allData_combined.root', # location of 'allData.root' file
  #'inputWS':'../inputs/ws/allData_combined.root', # location of 'allData.root' file
#  'inputWS':'$ROOT_IO//tuples/split_tuples/ggH/ws/allData_combined.root', # location of 'allData.root' file

  'cats':'auto', # auto: automatically inferred from input ws
  'catOffset':0, # add offset to category numbers (useful for categories from different allData.root files)
  'ext':'tutorial', # extension to add to output directory
  'year':'combined', # Use combined when merging all years in category (for plots)
  'nBinsPerGeV':4, #number of bins used in the fitting

  # transfer2 (per-category empirical correction) order control
  'transfer2Order':2, # default number of transfer2 parameters for every category
  'transfer2OrderMap':'ggHcat6:3', # per-category override (AN: higher order only where the data need it)

  # transfer2 sum rule: sum_c w_c a_i^c = 0 over the categories of a group.
  # Removes the transfer1 / transfer2 degeneracy (an overall shift of the
  # per-category correction can otherwise be absorbed by transfer1).
  'sumRule':False,
  'sumRuleGroups':'ggH', # comma separated list, or 'all'
  'sumRuleWeights':'equal', # 'equal' (default) or 'yield'

  # Core-PDF behaviour (AN2019_124): keep the public (group-shared) core
  # parameters floating in the workspace instead of freezing them after the
  # all-category pre-fit.  True = the common shape can adapt in the bias fits.
  'floatPublicCore':True,

  # Job submission options
  'batch':'local', # [condor,SGE,IC,local]
  'queue':'espresso' # for condor e.g. microcentury

}
