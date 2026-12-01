# Batch jobs of a tree step (photon_trees, lepton_trees): input list, job list, submission, merge into parts.
#   . common/tree_jobs.sh   in the run.sh of the step, after common/settings.sh
# The step sets before tree_locations:
#   treeSet          exp | lep | sim (output folder BASE/trees_<treeSet>, job name trees_<beam time>_<treeSet>)
#   mode             all | missing | test
#   treeList         list of the merged parts
#   filesPerJob      input files per job
#   partJobs         job outputs merged into one part
#   program          executable of the step folder
#   lastParameter    last program argument
#   list_inputs      function: input files, one per line
# then: tree_locations, skip_if_list_exists, run_tree_jobs <step folder>.

# output folder, events per job and job name of the tree set and mode
tree_locations() {
	outputBase=${BASE}/trees_${treeSet}
	nEvents=-1
	if [ ${mode} = test ]; then
		outputBase=${BASE}/trees_${treeSet}_test
		nEvents=500
	fi
	outputDir=${outputBase}/out
	jobName=trees_${BEAMTIME}_${treeSet}
}

# mode all: nothing to do if the tree list exists
skip_if_list_exists() {
	if [ ${mode} = all ] && [ -s ${treeList} ]; then
		log "trees ${treeSet}: using ${treeList} ($(wc -l < ${treeList}) parts)"
		exit 0
	fi
}

# input list of the tree set (same job grouping for "missing"); a different list from the conf or duplicate file names
# stop the step (outputs are named after the input file)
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

# submit the job list of the mode with the sendScript.sh of the step folder
submit() {
	local folder=$1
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
	export PROGRAM=${program}
	export PAR5=${nEvents}
	export PAR6=${BEAMTIME}
	export PAR7=${lastParameter}
	export RESOURCES="--mem=3000 --time=0-4:00:00 --partition main"
	export JOBARRAYFILE=jobarray_${jobName}_${mode}.dat
	export FILELIST=${jobList}
	export NFILESPERJOB=1
	export SBATCH_JOB_NAME=${jobName}
	submit_jobs ${folder}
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

# build, submit and wait; test: list the output; all: resubmit the jobs without output once, then merge
run_tree_jobs() {
	local folder=$1
	build_program ${folder}
	submit ${folder}
	wait_for_jobs ${jobName}
	if [ ${mode} = test ]; then
		run "ls -la ${outputDir}"
		exit 0
	fi
	if [ ${mode} = all ]; then
		mode=missing
		submit ${folder}
		wait_for_jobs ${jobName}
		merge_parts
	fi
}
