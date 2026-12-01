#!/bin/bash
# Lepton trees on the batch farm (virgo host shell): identified e+- with an ECAL cluster, for the ToT curves.
#   bash lepton_trees/run.sh <beam time> [all|missing|test]
#   all       (default) every DST of lists/<beam time>/dst/*.list, LEPTON_DSTS_PER_JOB per job; wait, resubmit the
#             missing jobs once, merge LEPTON_JOBS_PER_PART job outputs per part (<BASE>/trees_lep/parts) and write
#             the tree list LEP_TREES (lists/<beam time>/trees/leptons.list); skipped if the list exists.
#             Jobs still without output stop the merge (ALLOW_MISSING=1: merged without them, with a warning).
#   missing   only the jobs without output, no merge
#   test      one input file, 500 events, one batch job -> <BASE>/trees_lep_test/out
#   DRY=1     print the commands only
# The input list is kept for "missing"; a changed DST list stops the step.
usage() {
	sed -n '2,11p' $0
	exit 1
}
[ $# -ge 1 ] || usage
BEAMTIME=$1
mode=${2:-all}
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
. ${HERE}/../common/tree_jobs.sh
[[ "${mode}" =~ ^(all|missing|test)$ ]] || usage

treeSet=lep
program=makeLeptonTrees
lastParameter=${TREE_EVENT_MASK}
treeList=${LEP_TREES}
filesPerJob=${LEPTON_DSTS_PER_JOB}
partJobs=${LEPTON_JOBS_PER_PART}
tree_locations

# input files: every DST of the lists
list_inputs() {
	cat ${LISTS}/dst/*.list
}


skip_if_list_exists
run_tree_jobs ${HERE}
