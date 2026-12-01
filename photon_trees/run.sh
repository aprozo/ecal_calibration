#!/bin/bash
# Photon trees on the batch farm (virgo host shell).
#   bash photon_trees/run.sh <beam time> <exp|lep|sim> [all|missing|test]
#   exp       every DST_STRIDE-th DST of lists/<beam time>/dst/*.list
#   lep       lepton trees from every DST of the lists (for the ToT curves) -> trees/leptons.list
#   sim       SIM_DST_MAX DSTs of SIM_DST_DIR (SIM_DST_PATTERN), or (mar19) the photon trees of SIM_CONVERT_LIST converted
#   all       (default) every job, wait, resubmit the missing ones once, merge JOBS_PER_PART job outputs per part and
#             write the tree list lists/<beam time>/trees/data.list (exp) or simulation.list (sim); skipped if the list
#             exists (sim: also if the simulation fill SIM_FILL exists). Jobs still without output stop the merge
#             (ALLOW_MISSING=1: merged without them, with a warning).
#   missing   only the jobs without output, no merge
#   test      one input file, 500 events, one batch job -> <BASE>/trees_<exp|sim>_test/out
#   DRY=1     print the commands only
# The input list of a tree set is kept for "missing"; a changed conf (stride, simulation list) stops the step.
usage() {
	sed -n '2,15p' $0
	exit 1
}
[ $# -ge 2 ] || usage
BEAMTIME=$1
treeSet=$2
mode=${3:-all}
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${treeSet}" =~ ^(exp|lep|sim)$ ]] || usage
[[ "${mode}" =~ ^(all|missing|test)$ ]] || usage

# settings of the tree set
lastParameter=${TREE_EVENT_MASK}
if [ ${treeSet} = exp ]; then
	treeList=${EXP_TREES}
	filesPerJob=${DSTS_PER_JOB}
	partJobs=${JOBS_PER_PART}
elif [ ${treeSet} = lep ]; then
	treeList=${LEP_TREES}
	filesPerJob=${LEPTON_DSTS_PER_JOB}
	partJobs=${LEPTON_JOBS_PER_PART}
	lastParameter=lep${TREE_EVENT_MASK}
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
outputBase=${BASE}/trees_${treeSet}
nEvents=-1
if [ ${mode} = test ]; then
	outputBase=${BASE}/trees_${treeSet}_test
	nEvents=500
fi
outputDir=${outputBase}/out
jobName=trees_${BEAMTIME}_${treeSet}


# input files of the tree set from the conf, one per line
list_inputs() {
	if [ ${treeSet} = exp ]; then
		cat ${LISTS}/dst/*.list | awk -v stride=${DST_STRIDE} '(NR - 1) % stride == 0'
	elif [ ${treeSet} = lep ]; then
		cat ${LISTS}/dst/*.list
	elif [ -n "${SIM_CONVERT_LIST}" ]; then
		cat ${SIM_CONVERT_LIST}
	else
		find ${SIM_DST_DIR} -name "${SIM_DST_PATTERN}" | sort | head -n ${SIM_DST_MAX}
	fi
}

# input list of the tree set: kept (the job grouping stays the same for "missing"); a different list from the conf stops
# the step. Outputs are named after the input file: duplicate base names stop it too.
write_input_list() {
	local inputList=${outputBase}/input.list
	local newList=${outputBase}/input.list.new
	mkdir -p ${outputBase}
	list_inputs > ${newList}
	[ -s ${newList} ] || fail "no input files for ${treeSet}"
	if [ -s ${inputList} ] && ! cmp -s ${inputList} ${newList}; then
		fail "trees ${treeSet}: ${inputList} differs from the conf (stride, simulation list): remove ${outputBase} to restart"
	fi
	mv ${newList} ${inputList}
	local duplicates=$(awk -F/ '{ print $NF }' ${inputList} | sort | uniq -d | wc -l)
	if [ ${duplicates} -gt 0 ]; then
		fail "trees ${treeSet}: ${duplicates} duplicate file names in ${inputList} (outputs are named after the input)"
	fi
}

# output of a job: tree_<last input file of the job>.root (named so by sendScript.sh)
output_of_job() {
	echo ${outputDir}/tree_$(basename ${1##*,}).root
}

# job list: filesPerJob comma separated inputs per line; "missing": only jobs without output
write_job_list() {
	local jobList=${outputBase}/jobs_${mode}.list
	local groups=${outputBase}/jobs_all.list
	if [ ${mode} = test ]; then
		head -1 ${outputBase}/input.list > ${jobList}
		return
	fi
	awk -v n=${filesPerJob} '{ printf "%s%s", (NR == 1 ? "" : ((NR - 1) % n ? "," : "\n")), $0 } END { if (NR) print "" }' \
		${outputBase}/input.list > ${groups}
	if [ ${mode} = missing ]; then
		while read -r job; do
			[ -s $(output_of_job ${job}) ] || echo ${job}
		done < ${groups} > ${jobList}
	fi
}

# submit the job list of the mode with sendScript.sh
submit() {
	local jobList=${outputBase}/jobs_${mode}.list
	if [ "${DRY}" != 1 ]; then
		write_input_list
		write_job_list
		if [ ! -s ${jobList} ]; then
			log "trees ${treeSet}: nothing to submit"
			return
		fi
	fi
	export SUBMISSIONBASE=${SUB}/trees_${treeSet}
	export OUTPUTDIR=${outputDir}
	export FILENAME=tree
	export ENVIRONMENT=${DEFALL}
	export PROGRAM=makePhotonTrees
	export PAR5=${nEvents}
	export PAR6=${BEAMTIME}
	export PAR7=${lastParameter}
	export RESOURCES="--mem=3000 --time=0-4:00:00 --partition main"
	export JOBARRAYFILE=jobarray_${jobName}_${mode}.dat
	export FILELIST=${jobList}
	export NFILESPERJOB=1
	export SBATCH_JOB_NAME=${jobName}
	submit_jobs ${HERE}
}

# outputs of all jobs into outputs.list; jobs without output: stop, or (ALLOW_MISSING=1) a warning
collect_outputs() {
	local outputs=${outputBase}/outputs.list
	local nJobs=$(wc -l < ${outputBase}/jobs_all.list)
	local job
	while read -r job; do
		local output=$(output_of_job ${job})
		if [ -s ${output} ]; then
			echo ${output}
		fi
	done < ${outputBase}/jobs_all.list | sort -V > ${outputs}
	local nMissing=$((nJobs - $(wc -l < ${outputs})))
	if [ ${nMissing} -eq 0 ]; then
		return
	fi
	if [ "${ALLOW_MISSING}" = 1 ]; then
		log "WARNING trees ${treeSet}: ${nMissing} of ${nJobs} jobs without output, merged without them (ALLOW_MISSING=1)"
	else
		fail "trees ${treeSet}: ${nMissing} of ${nJobs} jobs without output (${outputDir}/log); rerun, or ALLOW_MISSING=1 to merge without them"
	fi
}

# job outputs -> parts of partJobs outputs (hadd, 4 in parallel), tree list; job outputs removed after the merge
merge_parts() {
	local partsDir=${outputBase}/parts
	local commands=${outputBase}/merge_commands.txt
	if [ "${DRY}" = 1 ]; then
		echo "[dry] merge ${outputDir}/tree_*.root, ${partJobs} per part -> ${partsDir}; list -> ${treeList}"
		return
	fi
	collect_outputs
	mkdir -p $(dirname ${treeList})
	if [ ${partJobs} -le 1 ]; then
		cp ${outputBase}/outputs.list ${treeList}
		log "trees ${treeSet}: $(wc -l < ${treeList}) parts in ${treeList}"
		return
	fi
	rm -rf ${partsDir}
	mkdir -p ${partsDir}
	awk -v n=${partJobs} -v dir=${partsDir} '
		(NR - 1) % n == 0 { if (NR > 1) print line; line = sprintf("%s/part_%04d.root", dir, (NR - 1) / n) }
		{ line = line " " $0 }
		END { print line }' ${outputBase}/outputs.list > ${commands}
	in_container "nice xargs -a ${commands} -L 1 -P 4 hadd -f -k > /dev/null 2>&1" || fail "trees ${treeSet}: hadd of the parts failed"
	ls ${partsDir}/part_*.root | sort -V > ${treeList}
	if [ $(wc -l < ${treeList}) -ne $(wc -l < ${commands}) ]; then
		fail "trees ${treeSet}: only $(wc -l < ${treeList}) of $(wc -l < ${commands}) parts merged"
	fi
	xargs rm -f < ${outputBase}/outputs.list
	log "trees ${treeSet}: $(wc -l < ${treeList}) parts in ${treeList}"
}


if [ ${treeSet} = sim ] && [ ${mode} = all ] && [ -s ${SIM_FILL} ]; then
	log "trees sim: not needed, simulation fill ${SIM_FILL} exists"
	exit 0
fi
if [ ${mode} = all ] && [ -s ${treeList} ]; then
	log "trees ${treeSet}: using ${treeList} ($(wc -l < ${treeList}) parts)"
	exit 0
fi
if [ ${treeSet} = sim ] && [ -z "${SIM_CONVERT_LIST}${SIM_DST_DIR}" ]; then
	fail "no simulation for ${BEAMTIME} (SIM_FILL, simulation.list, SIM_CONVERT_LIST or SIM_DST_DIR in the conf)"
fi

build_program ${HERE}
submit
wait_for_jobs ${jobName}
if [ ${mode} = test ]; then
	run "ls -la ${outputDir}"
	exit 0
fi
if [ ${mode} = all ]; then
	mode=missing
	submit
	wait_for_jobs ${jobName}
	merge_parts
fi
