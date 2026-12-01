#!/bin/bash
# Photon trees on the batch farm (virgo host shell).
#   bash photon_trees/run.sh <beam time> <exp|sim> [all|missing|test]
#   exp       every DST_STRIDE-th DST of lists/<beam time>/dst/*.list
#   sim       SIM_DST_MAX DSTs of SIM_DST_DIR (SIM_DST_PATTERN), or (mar19) the photon trees of SIM_CONVERT_LIST converted
#   all       (default) every job, wait, resubmit the missing ones once, merge JOBS_PER_PART job outputs per part and
#             write the tree list lists/<beam time>/trees/data.list or simulation.list; skipped if the list
#             exists (sim: also if the simulation fill SIM_FILL exists). Jobs still without output stop the merge
#             (ALLOW_MISSING=1: merged without them, with a warning).
#   missing   only the jobs without output, no merge
#   test      one input file, 500 events, one batch job -> <BASE>/trees_<exp|sim>_test/out
#   DRY=1     print the commands only
# The input list of a tree set is kept for "missing"; a changed conf (stride, simulation list) stops the step.
# Lepton trees: lepton_trees/run.sh.
usage() {
	sed -n '2,14p' $0
	exit 1
}
[ $# -ge 2 ] || usage
BEAMTIME=$1
treeSet=$2
mode=${3:-all}
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
. ${HERE}/../common/tree_jobs.sh
[[ "${treeSet}" =~ ^(exp|sim)$ ]] || usage
[[ "${mode}" =~ ^(all|missing|test)$ ]] || usage

# settings of the tree set
program=makePhotonTrees
lastParameter=${TREE_EVENT_MASK}
if [ ${treeSet} = exp ]; then
	treeList=${EXP_TREES}
	filesPerJob=${DSTS_PER_JOB}
	partJobs=${JOBS_PER_PART}
elif [ -n "${SIM_CONVERT_LIST}" ]; then
	treeList=${SIM_TREES}
	filesPerJob=${SIM_TREES_PER_JOB}
	partJobs=1
	lastParameter=convert
else
	treeList=${SIM_TREES}
	filesPerJob=${SIM_DSTS_PER_JOB}
	partJobs=${JOBS_PER_PART}
fi
tree_locations

# input files of the tree set from the conf, one per line
list_inputs() {
	if [ ${treeSet} = exp ]; then
		cat ${LISTS}/dst/*.list | awk -v stride=${DST_STRIDE} '(NR - 1) % stride == 0'
	elif [ -n "${SIM_CONVERT_LIST}" ]; then
		cat ${SIM_CONVERT_LIST}
	else
		find ${SIM_DST_DIR} -name "${SIM_DST_PATTERN}" | sort | head -n ${SIM_DST_MAX}
	fi
}


if [ ${treeSet} = sim ] && [ ${mode} = all ] && [ -s ${SIM_FILL} ]; then
	log "trees sim: not needed, simulation fill ${SIM_FILL} exists"
	exit 0
fi
skip_if_list_exists
if [ ${treeSet} = sim ] && [ -z "${SIM_CONVERT_LIST}${SIM_DST_DIR}" ]; then
	fail "no simulation for ${BEAMTIME} (SIM_FILL, simulation.list, SIM_CONVERT_LIST or SIM_DST_DIR in the conf)"
fi
run_tree_jobs ${HERE}
