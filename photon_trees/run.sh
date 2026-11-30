#!/bin/bash
# Photon trees on the batch farm (virgo host shell).
#   bash photon_trees/run.sh <beam time> <exp|sim> [all|missing|test]
#   exp       every STRIDE-th DST of lists/<beam time>/dst/*.list
#   sim       DSTs of SIMLIST, or (mar19) the photon trees of SIM_CONVERT_LIST converted
#   all       (default) every job, wait, resubmit the missing ones once, merge PART_JOBS job outputs per part and write
#             the tree list lists/<beam time>/trees/data.list (exp) or simulation.list (sim); skipped if the list exists
#             (sim: also if the simulation fill SIMFILL exists)
#   missing   only the jobs without output, no merge
#   test      one input file, 500 events, one batch job -> <BASE>/trees_<exp|sim>_test/out
#   DRY=1     print the commands only
usage() {
	sed -n '2,11p' $0
	exit 1
}
[ $# -ge 2 ] || usage
BEAMTIME=$1
treeSet=$2
mode=${3:-all}
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${treeSet}" =~ ^(exp|sim)$ ]] || usage
[[ "${mode}" =~ ^(all|missing|test)$ ]] || usage

# settings of the tree set
lastParameter=${TREE_KEEP}
if [ ${treeSet} = exp ]; then
	treeList=${EXP_TREES}
	filesPerJob=${FILES_PER_JOB}
	partJobs=${PART_JOBS}
elif [ -n "${SIM_CONVERT_LIST}" ]; then
	treeList=${SIM_TREES}
	filesPerJob=${SIM_CONVERT_PER}
	partJobs=1
	lastParameter=convert
else
	treeList=${SIM_TREES}
	filesPerJob=${SIM_FILES_PER_JOB:-${FILES_PER_JOB}}
	partJobs=${PART_JOBS}
fi
outputBase=${BASE}/trees_${treeSet}
nEvents=-1
if [ ${mode} = test ]; then
	outputBase=${BASE}/trees_${treeSet}_test
	nEvents=500
fi
outputDir=${outputBase}/out
jobName=trees_${BEAMTIME}_${treeSet}


# input files of the tree set, one per line (kept: the job grouping stays the same for "missing")
write_input_list() {
	local inputList=${outputBase}/input.list
	if [ -s ${inputList} ]; then
		return
	fi
	mkdir -p ${outputBase}
	if [ ${treeSet} = exp ]; then
		cat ${LISTS}/dst/*.list | awk -v stride=${STRIDE} '(NR - 1) % stride == 0' > ${inputList}
	elif [ -n "${SIM_CONVERT_LIST}" ]; then
		cp ${SIM_CONVERT_LIST} ${inputList}
	else
		eval ${SIMLIST} > ${inputList}
	fi
	[ -s ${inputList} ] || fail "no input files for ${treeSet}"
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
	awk -v n=${filesPerJob} '{ printf "%s%s", $0, (NR % n ? "," : "\n") } END { if (NR % n) print "" }' \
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

# job outputs -> parts of partJobs outputs (hadd, 4 in parallel), tree list; job outputs removed after the merge
merge_parts() {
	local partsDir=${outputBase}/parts
	local commands=${outputBase}/merge_commands.txt
	if [ "${DRY}" = 1 ]; then
		echo "[dry] merge ${outputDir}/tree_*.root, ${partJobs} per part -> ${partsDir}; list -> ${treeList}"
		return
	fi
	ls ${outputDir}/tree_*.root | sort -V > ${outputBase}/outputs.list
	mkdir -p $(dirname ${treeList})
	if [ ${partJobs} -le 1 ]; then
		cp ${outputBase}/outputs.list ${treeList}
		log "trees ${treeSet}: $(wc -l < ${treeList}) parts in ${treeList}"
		return
	fi
	mkdir -p ${partsDir}
	awk -v n=${partJobs} -v dir=${partsDir} '
		(NR - 1) % n == 0 { if (NR > 1) print line; line = sprintf("%s/part_%04d.root", dir, (NR - 1) / n) }
		{ line = line " " $0 }
		END { print line }' ${outputBase}/outputs.list > ${commands}
	in_container "nice xargs -a ${commands} -L 1 -P 4 hadd -f -k > /dev/null 2>&1"
	ls ${partsDir}/part_*.root | sort -V > ${treeList}
	if [ $(wc -l < ${treeList}) -ne $(wc -l < ${commands}) ]; then
		fail "trees ${treeSet}: only $(wc -l < ${treeList}) of $(wc -l < ${commands}) parts merged"
	fi
	xargs rm -f < ${outputBase}/outputs.list
	log "trees ${treeSet}: $(wc -l < ${treeList}) parts in ${treeList}"
}


if [ ${treeSet} = sim ] && [ ${mode} = all ] && [ -s ${SIMFILL} ]; then
	log "trees sim: not needed, simulation fill ${SIMFILL} exists"
	exit 0
fi
if [ ${mode} = all ] && [ -s ${treeList} ]; then
	log "trees ${treeSet}: using ${treeList} ($(wc -l < ${treeList}) parts)"
	exit 0
fi
if [ ${treeSet} = sim ] && [ -z "${SIM_CONVERT_LIST}${SIMLIST}" ]; then
	fail "no simulation for ${BEAMTIME} (SIMFILL, simulation.list, SIM_CONVERT_LIST or SIMLIST in the conf)"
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
