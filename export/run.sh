#!/bin/bash
# Export of a finished calibration (virgo host shell; programs in the container).
#   bash export/run.sh <beam time> <export|qa|save>
#   export    OUT/<EXPORT_NAME>.root and OUT/<EXPORT_NAME>/: ToT curves (HEmcCalPar ASCII of HYDRA_PARAM_FILE per version
#             in OUT/<EXPORT_NAME>/hydra, or the own ToT base with its gain periods), cell status, sector time scale,
#             non-linearity, pi0 cell factors
#   qa        QA plots and the one-page summary in OUT/qa/
#   save      into PARAMETERS (default parameters/<beam time>): results/<date>/ (exported tables, ROOT file,
#             qa_summary.pdf, photon_selection/ with the beta windows; files above 1 MB stay on lustre) and initial/<date>/
#             (CORR tables: start of the next run); both with link latest. Missing files are reported.
#   DRY=1     print the commands only
usage() {
	sed -n '2,12p' $0
	exit 1
}
[ $# -eq 2 ] || usage
BEAMTIME=$1
stage=$2
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${stage}" =~ ^(export|qa|save)$ ]] || usage
program=${HERE}/exportCalibration
maximumSize=1M


# point the link latest of a parameter folder to the set just written
set_latest() {
	local folder=$1
	local set=$2
	run "rm -f ${folder}/latest && ln -s ${set} ${folder}/latest"
}

# provenance of a saved set
write_source() {
	local file=$1
	local initial=none
	if [ -n "${INITIAL_SET}" ]; then
		initial=$(readlink -f ${INITIAL_SET})
	fi
	run "printf 'beamtime ${BEAMTIME}\nsaved $(date +%Y-%m-%d_%H:%M)\ncorr ${CORR}\n' > ${file}"
	run "echo initial ${initial} >> ${file}"
}

# copy the given tables of CORR into a folder; a missing one is reported
copy_tables() {
	local folder=$1
	shift
	local table
	for table in "$@"; do
		if [ "${DRY}" = 1 ] || [ -s ${CORR}/${table} ]; then
			run "cp ${CORR}/${table} ${folder}/"
		else
			log "save: missing ${CORR}/${table}, not saved"
		fi
	done
}

stage_export() {
	local hydraDir=${OUT}/${EXPORT_NAME}/hydra
	run "mkdir -p ${hydraDir}"
	if [ -s ${CORR}/tot_base.txt ]; then
		run "rm -f ${hydraDir}/tot_periods.txt"
	else
		[ -n "${HYDRA_PARAM_FILE}" ] || fail "export: no own ToT base and no HYDRA_PARAM_FILE in the conf"
		local dsts=$(for dayList in ${LISTS}/dst/*.list; do head -1 ${dayList}; done | paste -sd,)
		local arguments="${HYDRA_PARAM_FILE} ${dsts} ${CORR} ${hydraDir} ${EXPORT_NAME} ${BEAMTIME}"
		run "in_container '${program} hydra ${arguments} 2>&1 | awk \"/exportHydra/\"'" || fail "export hydra failed"
	fi
	run "in_container '${program} tables ${CORR} ${hydraDir} ${OUT}/${EXPORT_NAME} 2>&1 | awk \"/export:/\"'" ||
		fail "export tables failed"
	run "cp ${CORR}/pi0_cell_factors.txt ${OUT}/${EXPORT_NAME}/" || fail "export: no ${CORR}/pi0_cell_factors.txt"
	log "export: ${OUT}/${EXPORT_NAME}.root, ${OUT}/${EXPORT_NAME}/"
}

stage_qa() {
	run "mkdir -p ${OUT}/qa"
	run "in_container '${program} qa ${WORK} ${CORR} ${SIM_FILL} ${OUT}/qa ${BEAMTIME} ${TIE_PASSES} 2>&1 | awk \"/makeQaPlots/\"'" ||
		fail "qa failed"
	log "qa: ${OUT}/qa/"
}

stage_save() {
	local date=$(date +%Y%m%d_%H%M)
	local results=${PARAMETERS}/results/${date}
	local initial=${PARAMETERS}/initial/${date}

	# results: exported tables, ROOT file, QA summary (files above maximumSize stay on lustre)
	run "mkdir -p ${results}"
	local sources=""
	local source
	for source in ${OUT}/${EXPORT_NAME}/ ${OUT}/${EXPORT_NAME}.root ${OUT}/qa/qa_summary.pdf; do
		if [ "${DRY}" = 1 ] || [ -e ${source} ]; then
			sources="${sources} ${source}"
		else
			log "save: missing ${source}, not saved"
		fi
	done
	if [ -n "${sources}" ]; then
		run "rsync -a --prune-empty-dirs --max-size=${maximumSize} ${sources} ${results}/" || fail "save: rsync failed"
		run "find ${sources} -type f -size +${maximumSize} -printf 'save: left on lustre %p\n'"
	fi

	# photon selection of this calibration: beta windows (data, simulation) and their periods
	run "mkdir -p ${results}/photon_selection"
	copy_tables ${results}/photon_selection beta_periods.txt beta_windows.txt beta_windows_sim.txt
	write_source ${results}/source.txt
	set_latest ${PARAMETERS}/results ${date}

	# starting tables of the next run (cell-energy settings come from the conf)
	run "mkdir -p ${initial}"
	copy_tables ${initial} pi0_cell_factors.txt time_dependence_sector.txt nonlinearity.txt
	write_source ${initial}/source.txt
	set_latest ${PARAMETERS}/initial ${date}
	log "save: ${results}, ${initial}"
}


build_program ${HERE}
stage_${stage}
