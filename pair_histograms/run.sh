#!/bin/bash
# One calibration fill on the batch farm: one job per tree part with the tables of CORR, merged into WORK/<name>.root
# (virgo host shell).
#   bash pair_histograms/run.sh <beam time> <name> <exp|sim> [key=value ...]
#   exp: data trees (lists/<beam time>/trees/data.list) with the event selection of the conf
#   sim: simulation trees (simulation.list), simulation options of the conf
#   key=value: further options of fillHistograms (pair_histograms/fillHistograms.cpp), e.g. cent=2,7 beta=0
#   EXP_TREES=<list>, SIM_TREES=<list>: other tree lists (e.g. a few parts for a test); DRY=1: print the commands only
# The cell-energy settings of the conf (SOFT_CELL_ALPHA, CELL_THRESHOLD_MEV) are written into CORR before each fill.
usage() {
	sed -n '2,10p' $0
	exit 1
}
[ $# -ge 3 ] || usage
BEAMTIME=$1
name=$2
treeSet=$3
shift 3
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1

if [ ${treeSet} = exp ]; then
	treeList=${EXP_TREES}
	options="${DATA_FILL_OPTIONS} $*"
elif [ ${treeSet} = sim ]; then
	treeList=${SIM_TREES}
	options="${SIM_FILL_OPTIONS} $*"
else
	usage
fi
outputDir=${WORK}/${name}
jobName=${BEAMTIME}_${name}


# tree list with one distinct file name per part: the job output is named after its input, so parts with the same
# name in different folders get numbered links in the fill folder; a list of distinct names is used as it is
unique_inputs() {
	if [ "${DRY}" = 1 ] || [ $(xargs -n 1 basename < ${treeList} | sort -u | wc -l) -eq $(wc -l < ${treeList}) ]; then
		echo ${treeList}
		return
	fi
	local links=${outputDir}/inputs
	mkdir -p ${links}
	local number=0
	local tree
	for tree in $(cat ${treeList}); do
		number=$((number + 1))
		ln -sf ${tree} ${links}/$(printf 'part_%04d.root' ${number})
	done
	ls ${links}/part_*.root > ${outputDir}/inputs.list
	echo ${outputDir}/inputs.list
}

# cell-energy settings of the conf into CORR (read by fillHistograms and the export)
write_cell_settings() {
	run "echo ${SOFT_CELL_ALPHA} > ${CORR}/low_cell_alpha.txt && echo ${CELL_THRESHOLD_MEV} > ${CORR}/cell_threshold.txt" ||
		fail "fill ${name}: cannot write into ${CORR}"
}

# submit one job per tree part
submit() {
	if [ "${DRY}" != 1 ]; then
		[ -s ${treeList} ] || fail "fill ${name}: no tree list ${treeList}"
		rm -rf ${outputDir}
		mkdir -p ${outputDir}
	fi
	write_cell_settings
	export SUBMISSIONBASE=${SUB}/pair_histograms
	export OUTPUTDIR=${outputDir}
	export FILENAME=fill
	export ENVIRONMENT=${DEFALL}
	export PROGRAM=fillHistograms
	export PAR5=${CORR}
	export PAR6=$(echo ${options} | tr ' ' '+')
	export PAR7=
	export RESOURCES="--mem=4000 --time=0-3:00:00 --partition main"
	export JOBARRAYFILE=jobarray_${jobName}.dat
	export FILELIST=$(unique_inputs)
	export NFILESPERJOB=1
	export SBATCH_JOB_NAME=${jobName}
	submit_jobs ${HERE}
}

# all job outputs present -> WORK/<name>.root; job outputs removed
merge() {
	local outputs=${outputDir}/outputs.list
	if [ "${DRY}" = 1 ]; then
		echo "[dry] merge ${outputDir}/fill_*.root -> ${WORK}/${name}.root"
		return
	fi
	ls ${outputDir}/fill_*.root > ${outputs} 2> /dev/null
	if [ $(wc -l < ${outputs}) -ne $(wc -l < ${treeList}) ]; then
		fail "fill ${name}: only $(wc -l < ${outputs}) of $(wc -l < ${treeList}) jobs have an output (${outputDir}/log)"
	fi
	merge_files ${outputs} ${WORK}/${name}.root || fail "fill ${name}: merge failed"
	[ -s ${WORK}/${name}.root ] || fail "fill ${name}: merge failed"
	rm -rf ${outputDir}
	log "fill ${name}: ${WORK}/${name}.root (${options})"
}


build_program ${HERE}
submit
wait_for_jobs ${jobName}
merge
