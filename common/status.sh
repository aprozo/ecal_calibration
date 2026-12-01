# Where a run stands: one line per step with its outputs and their time; read only (no jobs, no programs).
#   . common/status.sh   after common/settings.sh, then show_status (PROGRAM_FOLDERS, STEPS: run.sh)

# modification time of a file or folder (empty if missing)
modified() {
	if [ -e "$1" ]; then
		date -r "$1" '+%Y-%m-%d %H:%M'
	fi
}

# one line: step, state (done | partial | rebuild | missing | not used), time, details
print_status() {
	printf '  %-8s %-9s %-16s %s\n' "$1" "$2" "$3" "$4"
	if [ -z "${firstOpenStep}" ] && [ "$2" != done ] && [ "$2" != "not used" ]; then
		firstOpenStep=$1
	fi
}

# parts of a tree list and how many of them are not on disk (one directory listing per folder, no stat per file)
describe_list() {
	local list=$1
	local nParts=$(wc -l < ${list})
	local folder
	local onDisk=$(for folder in $(sed 's|/[^/]*$||' ${list} | sort -u); do
		ls -f ${folder} 2> /dev/null | sed "s|^|${folder}/|"
	done)
	local nMissing=$((nParts - $(grep -cxF -f <(echo "${onDisk}") ${list})))
	if [ ${nMissing} -gt 0 ]; then
		echo "${nParts} parts, ${nMissing} not on disk (${list})"
	else
		echo "${nParts} parts (${list})"
	fi
}

# tree step without a list: running or stopped production in BASE/trees_<set>, or nothing
tree_production() {
	local step=$1
	local outputBase=${BASE}/trees_$2
	if [ ! -s ${outputBase}/input.list ]; then
		print_status ${step} missing "" "no tree list"
		return
	fi
	local nJobs="?"
	if [ -s ${outputBase}/jobs_all.list ]; then
		nJobs=$(wc -l < ${outputBase}/jobs_all.list)
	fi
	local nOutputs=$(ls ${outputBase}/out 2> /dev/null | grep -c '^tree_.*\.root$')
	print_status ${step} partial "$(modified ${outputBase}/out)" "no list yet (jobs running or stopped); ${nOutputs} of ${nJobs} job outputs in ${outputBase}/out"
}

# all tables present in CORR (names relative to CORR)
tables_present() {
	local table
	for table in "$@"; do
		[ -s ${CORR}/${table} ] || return 1
	done
}

status_build() {
	local nPrograms=0
	local nBuilt=0
	local versions=""
	local newest=""
	local folder
	for folder in ${PROGRAM_FOLDERS}; do
		local program=${REPO}/${folder}/$(awk '/^APP_NAME/ { print $3 }' ${REPO}/${folder}/Makefile)
		local stamp=$(cat ${REPO}/${folder}/build/hydra_version 2> /dev/null)
		nPrograms=$((nPrograms + 1))
		if [ -x ${program} ] && [ "${stamp}" = "${HYDRA_VERSION}" ]; then
			nBuilt=$((nBuilt + 1))
			if [ -z "${newest}" ] || [ ${program} -nt ${newest} ]; then
				newest=${program}
			fi
		elif [ -n "${stamp}" ] && [[ " ${versions} " != *" ${stamp} "* ]]; then
			versions="${versions} ${stamp}"
		fi
	done
	local details="${nBuilt} of ${nPrograms} programs built with hydra ${HYDRA_VERSION}"
	if [ -n "${versions}" ]; then
		details="${details}; others with hydra${versions}"
	fi
	if [ ${nBuilt} -eq ${nPrograms} ]; then
		print_status build done "$(modified ${newest})" "${details}"
	elif [ -n "${versions}" ]; then
		print_status build rebuild "" "${details}"
	else
		print_status build missing "" "${details}"
	fi
}

status_trees() {
	if [ -s ${EXP_TREES} ]; then
		print_status trees done "$(modified ${EXP_TREES})" "$(describe_list ${EXP_TREES})"
	else
		tree_production trees exp
	fi
}

status_leptons() {
	if [ "${TOT_FROM_LEPTONS}" != 1 ]; then
		print_status leptons "not used" "" "TOT_FROM_LEPTONS not 1 for this beam time"
		return
	fi
	local totBase=${WORK}/leptons/tot_base.txt
	if [ ! -s ${LEP_TREES} ]; then
		tree_production leptons lep
	elif [ -s ${totBase} ]; then
		print_status leptons done "$(modified ${totBase})" "ToT curves ${totBase}; trees $(describe_list ${LEP_TREES})"
	else
		print_status leptons partial "$(modified ${LEP_TREES})" "trees $(describe_list ${LEP_TREES}); no ToT curves yet"
	fi
}

status_start() {
	if [ -d ${WORK}/history/start ] && tables_present centrality.txt cell_status.txt; then
		print_status start done "$(modified ${WORK}/history/start)" "centrality.txt, cell_status.txt in ${CORR}"
	else
		print_status start missing "" ""
	fi
}

status_photons() {
	if [ -d ${WORK}/history/photons ] && tables_present beta_windows.txt beta_periods.txt; then
		print_status photons done "$(modified ${WORK}/history/photons)" "beta_windows.txt ($(grep -vc '^#' ${CORR}/beta_periods.txt) periods)"
	else
		print_status photons missing "" ""
	fi
}

# last cell iteration of the step cells: first time-dependence fit after it, else the last iteration
status_cells() {
	local firstSummary=${WORK}/pi0_1_summary.root
	if [ ! -s ${firstSummary} ]; then
		print_status cells missing "" ""
		return
	fi
	local last=$(cat ${WORK}/last_pi0 2> /dev/null)
	local summary
	for summary in $(ls ${WORK}/timedep_*_summary.root 2> /dev/null | sort -V); do
		if [ ${summary} -nt ${firstSummary} ]; then
			last=$(basename ${summary} | sed 's/^timedep_\([0-9]*\)_.*/\1/')
			break
		fi
	done
	print_status cells done "$(modified ${WORK}/pi0_${last}_summary.root)" "pi0 iterations 1-${last}"
}

status_timedep() {
	local nFits=$(ls ${WORK}/timedep_*_summary.root 2> /dev/null | wc -l)
	if [ -d ${WORK}/history/timedep ] && tables_present time_dependence_sector.txt; then
		print_status timedep done "$(modified ${WORK}/history/timedep)" "${nFits} time-dependence fits, last pi0 iteration $(cat ${WORK}/last_pi0 2> /dev/null)"
	elif [ ${nFits} -gt 0 ]; then
		print_status timedep partial "" "${nFits} time-dependence fits, stage not finished"
	else
		print_status timedep missing "" ""
	fi
}

status_sim() {
	local trees="no tree list"
	if [ -s ${SIM_TREES} ]; then
		trees="trees $(describe_list ${SIM_TREES})"
	fi
	if [ ! -s ${SIM_FILL} ]; then
		print_status sim missing "" "no fill ${SIM_FILL}; ${trees}"
	elif tables_present sim_cell_scale.txt sim_response.txt beta_windows_sim.txt centrality_sim.txt; then
		print_status sim done "$(modified ${SIM_FILL})" "fill ${SIM_FILL}; ${trees}"
	else
		print_status sim partial "$(modified ${SIM_FILL})" "fill ${SIM_FILL}, simulation tables missing in ${CORR}"
	fi
}

status_tie() {
	local nFits=$(ls ${WORK}/escale_*_summary.root 2> /dev/null | wc -l)
	local result=""
	if [ -s ${WORK}/tie_summary.txt ]; then
		result="; $(cat ${WORK}/tie_summary.txt)"
	fi
	if [ -d ${WORK}/history/tie ] && [ ! ${WORK}/history/before_tie -nt ${WORK}/history/tie ]; then
		print_status tie done "$(modified ${WORK}/history/tie)" "${nFits} energy-scale fits${result}"
	elif [ -d ${WORK}/history/before_tie ]; then
		print_status tie partial "$(modified ${WORK}/history/before_tie)" "started, ${nFits} energy-scale fits, not finished"
	else
		print_status tie missing "" ""
	fi
}

status_final() {
	local summary=${WORK}/final_summary.root
	if [ ! -s ${summary} ]; then
		print_status final missing "" ""
		return
	fi
	local peak=$(sed -n 's/^pi0: all cells: //p' ${WORK}/final_summary.txt 2> /dev/null)
	print_status final done "$(modified ${summary})" "${peak:-${summary}}"
}

status_export() {
	if [ -s ${OUT}/${EXPORT_NAME}.root ] && [ -d ${OUT}/${EXPORT_NAME} ]; then
		print_status export done "$(modified ${OUT}/${EXPORT_NAME}.root)" "${OUT}/${EXPORT_NAME}.root, ${OUT}/${EXPORT_NAME}/"
	else
		print_status export missing "" ""
	fi
}

status_qa() {
	if [ -s ${OUT}/qa/qa_summary.pdf ]; then
		print_status qa done "$(modified ${OUT}/qa/qa_summary.pdf)" "${OUT}/qa/qa_summary.pdf"
	else
		print_status qa missing "" ""
	fi
}

# saved set: latest in PARAMETERS/results and the CORR it was saved from
status_save() {
	local latest=${PARAMETERS}/results/latest
	if [ ! -e ${latest} ]; then
		print_status save missing "" "no ${latest}"
		return
	fi
	local saved=$(awk '$1 == "saved" { print $2 }' ${latest}/source.txt 2> /dev/null | tr _ ' ')
	local corr=$(awk '$1 == "corr" { print $2 }' ${latest}/source.txt 2> /dev/null)
	local details="${latest} -> $(readlink ${latest})"
	if [ "${corr}" != "${CORR}" ]; then
		details="${details} (saved from ${corr:-unknown})"
	fi
	print_status save done "${saved:-$(modified ${latest}/)}" "${details}"
}


show_status() {
	local state="not created yet"
	if [ -d ${BASE} ]; then
		state="exists"
	fi
	echo "${BEAMTIME}: output folder ${BASE} (${state}), hydra ${HYDRA_VERSION}, initial parameters ${INITIAL_SET:-none}"
	firstOpenStep=""
	local step
	for step in ${STEPS}; do
		status_${step}
	done
	echo "next step: ${firstOpenStep:-none, all done}"
}
