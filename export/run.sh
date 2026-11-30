#!/bin/bash
# Export of a finished calibration (virgo host shell; programs in the container).
#   bash export/run.sh <beam time> <export|qa|save>
#   export    OUT/<NAME>.root and OUT/<NAME>/: ToT curves (HEmcCalPar ASCII per version in OUT/<NAME>/hydra, or the own
#             ToT base with its gain periods), cell status, sector time scale, non-linearity, pi0 cell factors
#   qa        QA plots and the one-page summary in OUT/qa/
#   save      into the repo: parameters/<beam time>/results/<date>/ (exported tables, ROOT file, qa_summary.pdf,
#             photon_selection/ with the beta windows; files above 1 MB stay on lustre) and initial/<date>/ (CORR
#             tables: start of the next run); both with link latest
#   DRY=1     print the commands only
usage() {
	sed -n '2,10p' $0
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
	run "printf 'beamtime ${BEAMTIME}\nsaved $(date +%Y-%m-%d_%H:%M)\ncorr ${CORR}\n' > ${file}"
	run "echo initial $(readlink -f ${INITIAL_SET:-none} 2> /dev/null || echo none) >> ${file}"
}

stage_export() {
	local hydraDir=${OUT}/${NAME}/hydra
	run "mkdir -p ${hydraDir}"
	if [ -s ${CORR}/tot_base.txt ]; then
		run "rm -f ${hydraDir}/tot_periods.txt"
	else
		local dsts=$(for dayList in ${LISTS}/dst/*.list; do head -1 ${dayList}; done | paste -sd,)
		local arguments="${PARAMS} ${dsts} ${CORR} ${hydraDir} ${NAME} ${BEAMTIME}"
		run "in_container '${program} hydra ${arguments} 2>&1 | grep exportHydra'"
	fi
	run "in_container '${program} tables ${CORR} ${hydraDir} ${OUT}/${NAME} 2>&1 | grep export:'"
	run "cp ${CORR}/pi0_cell_factors.txt ${OUT}/${NAME}/"
	log "export: ${OUT}/${NAME}.root, ${OUT}/${NAME}/"
}

stage_qa() {
	run "mkdir -p ${OUT}/qa"
	run "in_container '${program} qa ${WORK} ${CORR} ${SIMFILL} ${OUT}/qa ${BEAMTIME} 2>&1 | grep makeQaPlots'"
	log "qa: ${OUT}/qa/"
}

stage_save() {
	local date=$(date +%Y%m%d_%H%M)
	local results=${PARAMETERS}/results/${date}
	local initial=${PARAMETERS}/initial/${date}

	# results: exported tables, ROOT file, QA summary (files above maximumSize stay on lustre)
	run "mkdir -p ${results}"
	local sources="${OUT}/${NAME}/ ${OUT}/${NAME}.root ${OUT}/qa/qa_summary.pdf"
	run "rsync -a --prune-empty-dirs --max-size=${maximumSize} ${sources} ${results}/"
	run "find ${OUT}/${NAME} -type f -size +${maximumSize} -printf 'save: left on lustre %p\n'"

	# photon selection of this calibration: beta windows (data, simulation) and their periods
	run "mkdir -p ${results}/photon_selection"
	local selectionTable
	for selectionTable in beta_periods.txt beta_windows.txt beta_windows_sim.txt; do
		if [ "${DRY}" = 1 ] || [ -s ${CORR}/${selectionTable} ]; then
			run "cp ${CORR}/${selectionTable} ${results}/photon_selection/"
		fi
	done
	write_source ${results}/source.txt
	set_latest ${PARAMETERS}/results ${date}

	# starting tables of the next run
	run "mkdir -p ${initial}"
	local table
	local tables="pi0_cell_factors.txt time_dependence_sector.txt nonlinearity.txt low_cell_alpha.txt cell_threshold.txt"
	for table in ${tables}; do
		if [ "${DRY}" = 1 ] || [ -s ${CORR}/${table} ]; then
			run "cp ${CORR}/${table} ${initial}/"
		fi
	done
	write_source ${initial}/source.txt
	set_latest ${PARAMETERS}/initial ${date}
	log "save: ${results}, ${initial}"
}


build_program ${HERE}
stage_${stage}
