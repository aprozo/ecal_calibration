#!/bin/bash
# Calibration stages: fills on the batch farm (pair_histograms/run.sh), fits here (on vae25).
#   bash calibration/run.sh <beam time> <stage>
#   leptons   ToT curves of the cells from the lepton trees LEP_TREES (TOT_FROM_LEPTONS=1) -> WORK/leptons
#   start     starting tables into CORR (initial set, ToT base), fill without corrections: centrality.txt,
#             cell_status.txt (information only); simulation tables of an earlier run stay
#   cells     pi0 cell iterations until the median |change| < CELL_TOLERANCE (relative when started from an initial set)
#   timedep   sector time dependence, cell iterations in between
#   sim       simulation tables, simulation beta windows (photon_selection) and the simulation fill SIM_FILL
#             (skipped if it exists)
#   tie       non-linearity tied to the simulated true pairs: with TIE_DATA_HISTS one pass on the histograms of the
#             analysis (export and refill between passes); otherwise own fills, each pass followed by a relative
#             cell iteration, until |d(E)| < TIE_TOLERANCE (at most TIE_PASSES); residuals in WORK/tie_summary.txt
#   final     validation fill with all corrections (WORK/final_summary.root, printout in final_summary.txt)
#   DRY=1     print the commands only
# Tables in CORR, fills and fit summaries in WORK, a copy of CORR after each stage in WORK/history/<stage>.
# Iteration counts and tolerances: common/settings.sh. A failing fit stops the stage.
usage() {
	sed -n '2,17p' $0
	exit 1
}
[ $# -eq 2 ] || usage
BEAMTIME=$1
stage=$2
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${stage}" =~ ^(leptons|start|cells|timedep|sim|tie|final)$ ]] || usage

# tables of the simulation (not removed by the step start)
SIM_TABLES="sim_cell_scale.txt sim_response.txt beta_windows_sim.txt centrality_sim.txt"


# fill <name> <exp|sim> [key=value ...]: batch fill into WORK/<name>.root
fill() {
	bash ${REPO}/pair_histograms/run.sh ${BEAMTIME} "$@" || exit 1
}

# one fit step of the calibration program (calibration/analysis.cc), output printed; stops on failure
fit() {
	run "with_hydra '${HERE}/calibration $*'" || fail "fit $1 failed"
}

# copy of the tables after a stage
snapshot() {
	run "rm -rf ${WORK}/history/$1 && cp -r ${CORR} ${WORK}/history/$1"
}

# last pi0 iteration done (0: none)
last_iteration() {
	if [ "${DRY}" = 1 ]; then
		echo 1
	elif [ -s ${WORK}/last_pi0 ]; then
		cat ${WORK}/last_pi0
	else
		echo 0
	fi
}

# fills and summaries of the pi0 iterations after <last> (left from an earlier, longer run; they would enter the QA)
remove_iterations_after() {
	local last=$1
	if [ "${DRY}" = 1 ]; then
		echo "[dry] rm ${WORK}/pi0_<k>.root, pi0_<k>_summary.root for k > ${last}"
		return
	fi
	local file
	for file in ${WORK}/pi0_*.root; do
		[ -e ${file} ] || continue
		local iteration=$(basename ${file} | sed 's/^pi0_\([0-9]*\).*/\1/')
		if [[ "${iteration}" =~ ^[0-9]+$ ]] && [ ${iteration} -gt ${last} ]; then
			rm -f ${file}
		fi
	done
}

# pi0 cell iterations first..last until the median |change| < CELL_TOLERANCE; mode rel: target = median cell peak
iterate() {
	local iteration=$1
	local lastAllowed=$2
	local mode=$3
	local output
	local medianChange
	while [ ${iteration} -le ${lastAllowed} ]; do
		fill pi0_${iteration} exp ${MULT_CLASS_OPTION}
		local summary=${WORK}/pi0_${iteration}_summary.root
		if [ "${DRY}" = 1 ]; then
			fit "pi0 ${WORK}/pi0_${iteration}.root ${CORR} ${summary} ${mode}"
			echo "[dry] ... further iterations until converged"
			return
		fi
		if ! output=$(fit "pi0 ${WORK}/pi0_${iteration}.root ${CORR} ${summary} ${mode}"); then
			echo "${output}"
			exit 1
		fi
		echo "${output}" | grep "pi0:"
		snapshot pi0_${iteration}
		echo ${iteration} > ${WORK}/last_pi0
		medianChange=$(echo "${output}" | sed -n 's/.*|change| median \([0-9.]*\),.*/\1/p')
		[ -n "${medianChange}" ] || fail "pi0 iteration ${iteration}: no fit result"
		if awk -v change=${medianChange} -v tolerance=${CELL_TOLERANCE} 'BEGIN { exit !(change < tolerance) }'; then
			log "converged after iteration ${iteration} (median |change| ${medianChange})"
			return
		fi
		iteration=$((iteration + 1))
	done
	log "WARNING: not converged after iteration ${lastAllowed} (median |change| ${medianChange})"
}

# largest |d(E)| printed by the escale fit ("d(E): 120:-0.0060 150:...")
largest_offset() {
	sed -n 's/.*d(E)://p' | tr ' ' '\n' | awk -F: 'NF == 2 { v = $2 < 0 ? -$2 : $2; if (v > m) m = v } END { print m + 0 }'
}

# initial set into CORR; the sector time scale only from a set of the same beam time (cell-energy settings: conf)
use_initial_parameters() {
	if [ -z "${INITIAL_SET}" ]; then
		log "initial parameters: none (from scratch)"
		return
	fi
	local setBeamTime=$(awk '$1 == "beamtime" { print $2 }' ${INITIAL_SET}/source.txt 2> /dev/null)
	log "initial parameters: $(readlink -f ${INITIAL_SET}) (beam time ${setBeamTime})"
	run "cp ${INITIAL_SET}/pi0_cell_factors.txt ${INITIAL_SET}/nonlinearity.txt ${CORR}/" || fail "initial set ${INITIAL_SET} incomplete"
	if [ "${setBeamTime}" = "${BEAMTIME}" ]; then
		run "cp ${INITIAL_SET}/time_dependence_sector.txt ${CORR}/" || fail "initial set ${INITIAL_SET} incomplete"
	fi
}

# data tables of CORR removed; the simulation tables stay (the step sim is skipped while SIM_FILL exists)
remove_data_tables() {
	if [ "${DRY}" = 1 ]; then
		echo "[dry] rm ${CORR}/*.txt except ${SIM_TABLES}"
		return
	fi
	local table
	for table in ${CORR}/*.txt; do
		[ -e ${table} ] || continue
		if [[ " ${SIM_TABLES} " != *" $(basename ${table}) "* ]]; then
			rm -f ${table}
		fi
	done
}


stage_leptons() {
	if [ "${TOT_FROM_LEPTONS}" != 1 ]; then
		log "leptons: not used for this beam time"
		return
	fi
	run "mkdir -p ${WORK}/leptons"
	fit "totcurves ${LEP_TREES} ${WORK}/leptons ${WORK}/leptons/summary.root ${BEAM_DAYS/ /,} ${TOT_RPC_LOSS_FILE}"
}

stage_start() {
	run "mkdir -p ${CORR} ${WORK}/history"
	remove_data_tables
	remove_iterations_after 0
	run "rm -f ${WORK}/last_pi0 ${WORK}/timedep_*_summary.root ${WORK}/escale_*_summary.root"
	use_initial_parameters

	# own ToT base with its gain periods: from the lepton step, or given files
	if [ "${TOT_FROM_LEPTONS}" = 1 ]; then
		TOT_BASE_FILE=${WORK}/leptons/tot_base.txt
		TOT_GAIN_PERIODS_FILE=${WORK}/leptons/tot_base_periods_orig.txt
	fi
	if [ -n "${TOT_BASE_FILE}" ]; then
		run "cp ${TOT_BASE_FILE} ${CORR}/tot_base.txt" || fail "no ${TOT_BASE_FILE}"
	fi
	if [ -n "${TOT_GAIN_PERIODS_FILE}" ]; then
		run "cp ${TOT_GAIN_PERIODS_FILE} ${CORR}/tot_base_periods_orig.txt" || fail "no ${TOT_GAIN_PERIODS_FILE}"
		fit "gainperiods ${CORR}"
	fi

	# without an initial set the start fills use no corrections
	local startOptions="beta=0"
	if [ -z "${INITIAL_SET}" ]; then
		startOptions="beta=0 cells=0 time=0 nonlin=0"
	fi
	fill start exp ${startOptions}
	fit "centrality ${WORK}/start.root ${CORR}"
	fit "status ${WORK}/start.root ${CORR}"
	snapshot start
}

stage_cells() {
	remove_iterations_after 0
	if [ -n "${INITIAL_SET}" ]; then
		iterate 1 ${CELL_ITERATIONS} rel
	else
		iterate 1 ${CELL_ITERATIONS}
	fi
}

stage_timedep() {
	local firstIterations=${TIMEDEP_CELL_ITERATIONS% *}
	local secondIterations=${TIMEDEP_CELL_ITERATIONS#* }
	local last=$(last_iteration)
	remove_iterations_after ${last}
	run "rm -f ${WORK}/timedep_*_summary.root"
	fit "timedep ${WORK}/pi0_${last}.root ${CORR} ${WORK}/timedep_${last}_summary.root"
	iterate $((last + 1)) $((last + firstIterations))
	last=$(last_iteration)
	fit "timedep ${WORK}/pi0_${last}.root ${CORR} ${WORK}/timedep_${last}_summary.root"
	iterate $((last + 1)) $((last + secondIterations))
	snapshot timedep
}

stage_sim() {
	if [ -s ${SIM_FILL} ]; then
		log "sim: using ${SIM_FILL}"
		return
	fi
	[ "${DRY}" = 1 ] || [ -s ${SIM_TREES} ] || fail "sim: no simulation trees ${SIM_TREES} (step trees sim)"
	run "rm -f $(printf "${CORR}/%s " ${SIM_TABLES})"
	fill sim_1 sim beta=0
	fit "centrality ${WORK}/sim_1.root ${CORR} 1"
	fit "simscale ${WORK}/sim_1.root ${CORR} 1"
	fill sim_2 sim beta=0
	fit "simscale ${WORK}/sim_2.root ${CORR} 2"
	bash ${REPO}/photon_selection/run.sh ${BEAMTIME} sim || exit 1
	fill sim_final sim ${MULT_CLASS_OPTION}
	if [ ${SIM_FILL} != ${WORK}/sim_final.root ]; then
		run "cp ${WORK}/sim_final.root ${SIM_FILL}"
	fi
	snapshot sim
}

# one tie pass on the histograms of the analysis (TIE_DATA_HISTS, TIE_SIM_HISTS), filled with the exported tables of
# this CORR; the next pass after export and a new data fill of the analysis
stage_tie_analysis() {
	[ "${DRY}" = 1 ] || [ -s ${TIE_DATA_HISTS} ] || fail "tie: no ${TIE_DATA_HISTS}"
	[ "${DRY}" = 1 ] || [ -s ${TIE_SIM_HISTS} ] || fail "tie: no ${TIE_SIM_HISTS}"
	local pass=1
	while [ -e ${WORK}/escale_${pass}_summary.root ]; do pass=$((pass + 1)); done
	local output
	if ! output=$(fit "escale ${TIE_DATA_HISTS} ${TIE_SIM_HISTS} ${CORR} ${WORK}/escale_${pass}_summary.root"); then
		echo "${output}"
		exit 1
	fi
	echo "${output}" | grep "offset"
	run "cp ${CORR}/nonlinearity_sim.txt ${CORR}/nonlinearity.txt"
	echo "pass ${pass} residual $(echo "${output}" | largest_offset)" >> ${WORK}/tie_summary.txt
	log "tie pass ${pass} on the analysis histograms: nonlinearity.txt updated (export, refill the analysis data, tie again)"
	snapshot tie
}

stage_tie() {
	if [ -n "${TIE_DATA_HISTS}" ]; then
		stage_tie_analysis
		return
	fi
	[ "${DRY}" = 1 ] || [ -s ${SIM_FILL} ] || fail "tie: no simulation fill ${SIM_FILL}"
	remove_iterations_after $(last_iteration)
	run "rm -f ${CORR}/nonlinearity_sim.txt ${WORK}/escale_*_summary.root"
	[ "${DRY}" = 1 ] || rm -f ${WORK}/tie_summary.txt
	if [ -z "${INITIAL_SET}" ]; then
		run "rm -f ${CORR}/nonlinearity.txt"
	fi
	snapshot before_tie
	local dataFill=${WORK}/tie_0.root
	fill tie_0 exp ${MULT_CLASS_OPTION}

	local pass
	local output
	local largest=""
	local converged=0
	for pass in $(seq 1 ${TIE_PASSES}); do
		local summary=${WORK}/escale_${pass}_summary.root
		if [ "${DRY}" = 1 ]; then
			fit "escale ${dataFill} ${SIM_FILL} ${CORR} ${summary}"
		else
			if ! output=$(fit "escale ${dataFill} ${SIM_FILL} ${CORR} ${summary}"); then
				echo "${output}"
				exit 1
			fi
			echo "${output}" | grep "offset"
			[ -s ${CORR}/nonlinearity_sim.txt ] || fail "tie: no nonlinearity_sim.txt"
			largest=$(echo "${output}" | largest_offset)
			if [ ${pass} -gt 1 ] && awk -v offset=${largest} -v tolerance=${TIE_TOLERANCE} 'BEGIN { exit !(offset < tolerance) }'; then
				log "tie: residual ${largest} < ${TIE_TOLERANCE} after $((pass - 1)) pass(es)"
				converged=1
				break
			fi
		fi
		run "cp ${CORR}/nonlinearity_sim.txt ${CORR}/nonlinearity.txt"
		log "tie pass ${pass}: nonlinearity.txt = simulation tie; relative cell iteration"
		local last=$(last_iteration)
		iterate $((last + 1)) $((last + TIE_CELL_ITERATIONS)) rel
		dataFill=${WORK}/pi0_$(last_iteration).root
		if [ "${DRY}" = 1 ]; then
			break
		fi
	done
	if [ "${DRY}" != 1 ] && [ ${converged} = 0 ]; then
		log "WARNING tie: not converged after ${TIE_PASSES} passes, residual ${largest} (tolerance ${TIE_TOLERANCE}) in the last pass; its tie is applied"
	fi
	[ "${DRY}" = 1 ] || echo "residual ${largest} tolerance ${TIE_TOLERANCE} converged ${converged} fits ${pass}" > ${WORK}/tie_summary.txt
	snapshot tie
}

stage_final() {
	local arguments="pi0 ${WORK}/final.root ${CORR} ${WORK}/final_summary.root check"
	local output
	[ "${DRY}" = 1 ] || rm -f ${WORK}/final_summary.txt
	fill final exp ${MULT_CLASS_OPTION}
	if [ "${DRY}" = 1 ]; then
		fit "${arguments}"
		return
	fi
	if ! output=$(fit "${arguments}"); then
		echo "${output}"
		exit 1
	fi
	echo "${output}" | tee ${WORK}/final_summary.txt
}


build_program ${HERE}
log "${stage}  (CORR ${CORR}, WORK ${WORK}, initial parameters ${INITIAL_SET:-none})"
stage_${stage}
