#!/bin/bash
# Calibration stages: fills on the batch farm (pair_histograms/run.sh), fits here in the container (virgo host shell).
#   bash calibration/run.sh <beam time> <stage>
#   start     starting tables into CORR (initial set, ToT base, soft-cell settings), fill without corrections:
#             centrality.txt, cell_status.txt (information only)
#   cells     pi0 cell iterations until the median |change| < 0.2 % (relative when started from an initial set)
#   timedep   sector time dependence, cell iterations in between
#   sim       simulation tables, simulation beta windows (photon_selection) and the simulation fill SIMFILL
#             (skipped if it exists)
#   tie       non-linearity tied to the simulated true pairs; each pass followed by a relative cell iteration,
#             until |d(E)| < 0.3 % (at most TIE_PASSES); with TIE_SMEAR the data are smeared for the comparison
#   final     validation fill with all corrections (WORK/final_summary.root)
#   DRY=1     print the commands only
# Tables in CORR, fills and fit summaries in WORK, a copy of CORR after each stage in WORK/history/<stage>.
usage() {
	sed -n '2,14p' $0
	exit 1
}
[ $# -eq 2 ] || usage
BEAMTIME=$1
stage=$2
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${stage}" =~ ^(start|cells|timedep|sim|tie|final)$ ]] || usage


# fill <name> <exp|sim> [key=value ...]: batch fill into WORK/<name>.root
fill() {
	bash ${REPO}/pair_histograms/run.sh ${BEAMTIME} "$@" || exit 1
}

# one fit step of the calibration program (calibration/analysis.cc), output printed
fit() {
	run "in_container '${HERE}/calibration $*'"
}

# copy of the tables after a stage
snapshot() {
	run "rm -rf ${WORK}/history/$1 && cp -r ${CORR} ${WORK}/history/$1"
}

# last pi0 iteration done
last_iteration() {
	if [ "${DRY}" = 1 ]; then
		echo 1
	else
		cat ${WORK}/last_pi0
	fi
}

# pi0 cell iterations first..last until the median |change| < 0.2 %; mode rel: target = median cell peak
iterate() {
	local iteration=$1
	local lastAllowed=$2
	local mode=$3
	while [ ${iteration} -le ${lastAllowed} ]; do
		fill pi0_${iteration} exp cent=${CELL_CLASSES}
		local summary=${WORK}/pi0_${iteration}_summary.root
		if [ "${DRY}" = 1 ]; then
			fit "pi0 ${WORK}/pi0_${iteration}.root ${CORR} ${summary} ${mode}"
			echo "[dry] ... further iterations until converged"
			return
		fi
		local output=$(fit "pi0 ${WORK}/pi0_${iteration}.root ${CORR} ${summary} ${mode}")
		echo "${output}" | grep "pi0:"
		snapshot pi0_${iteration}
		echo ${iteration} > ${WORK}/last_pi0
		local medianChange=$(echo "${output}" | sed -n 's/.*|change| median \([0-9.]*\),.*/\1/p')
		[ -n "${medianChange}" ] || fail "pi0 iteration ${iteration}: no fit result"
		if awk -v change=${medianChange} 'BEGIN { exit !(change < 0.002) }'; then
			log "converged after iteration ${iteration} (median |change| ${medianChange})"
			return
		fi
		iteration=$((iteration + 1))
	done
	log "not converged after iteration ${lastAllowed}"
}

# largest |d(E)| printed by the escale fit ("d(E): 120:-0.0060 150:...")
largest_offset() {
	sed -n 's/.*d(E)://p' | tr ' ' '\n' | awk -F: 'NF == 2 { v = $2 < 0 ? -$2 : $2; if (v > m) m = v } END { print m + 0 }'
}

# initial set into CORR (cells matched by sector/position); the sector time scale only from a set of the same beam time
use_initial_parameters() {
	if [ -z "${INITIAL_SET}" ]; then
		log "initial parameters: none (from scratch)"
		return
	fi
	local setBeamTime=$(awk '$1 == "beamtime" { print $2 }' ${INITIAL_SET}/source.txt 2> /dev/null)
	log "initial parameters: $(readlink -f ${INITIAL_SET}) (beam time ${setBeamTime})"
	run "cp ${INITIAL_SET}/pi0_cell_factors.txt ${INITIAL_SET}/nonlinearity.txt ${CORR}/"
	if [ "${setBeamTime}" = "${BEAMTIME}" ]; then
		run "cp ${INITIAL_SET}/time_dependence_sector.txt ${CORR}/"
	fi
	for table in low_cell_alpha.txt cell_threshold.txt; do
		if [ -s ${INITIAL_SET}/${table} ]; then
			run "cp ${INITIAL_SET}/${table} ${CORR}/"
		fi
	done
}


stage_start() {
	run "mkdir -p ${CORR} ${WORK}/history && rm -f ${CORR}/*.txt"
	use_initial_parameters

	# own ToT base (mar19) and cell-level settings of the conf (after the initial set: the conf wins)
	if [ -n "${TOT_BASE}" ]; then
		run "cp ${TOT_BASE} ${CORR}/tot_base.txt"
	fi
	if [ -n "${TOT_BASE_PERIODS}" ]; then
		run "cp ${TOT_BASE_PERIODS} ${CORR}/tot_base_periods_orig.txt"
		fit "gainperiods ${CORR}"
	fi
	if [ -n "${LOW_CELL_ALPHA}" ]; then
		run "echo ${LOW_CELL_ALPHA} > ${CORR}/low_cell_alpha.txt"
	fi
	if [ -n "${CELL_THRESHOLD}" ]; then
		run "echo ${CELL_THRESHOLD} > ${CORR}/cell_threshold.txt"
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
	if [ -n "${INITIAL_SET}" ]; then
		iterate 1 8 rel
	else
		iterate 1 8
	fi
}

stage_timedep() {
	local last=$(last_iteration)
	fit "timedep ${WORK}/pi0_${last}.root ${CORR} ${WORK}/timedep_${last}_summary.root"
	iterate $((last + 1)) $((last + 6))
	last=$(last_iteration)
	fit "timedep ${WORK}/pi0_${last}.root ${CORR} ${WORK}/timedep_${last}_summary.root"
	iterate $((last + 1)) $((last + 4))
	snapshot timedep
}

stage_sim() {
	if [ -s ${SIMFILL} ]; then
		log "sim: using ${SIMFILL}"
		return
	fi
	[ "${DRY}" = 1 ] || [ -s ${SIM_TREES} ] || fail "sim: no simulation trees ${SIM_TREES} (step trees sim)"
	run "rm -f ${CORR}/sim_cell_scale.txt ${CORR}/sim_response.txt ${CORR}/beta_windows_sim.txt ${CORR}/centrality_sim.txt"
	fill sim_1 sim beta=0
	fit "centrality ${WORK}/sim_1.root ${CORR} 1"
	fit "simscale ${WORK}/sim_1.root ${CORR} 1"
	fill sim_2 sim beta=0
	fit "simscale ${WORK}/sim_2.root ${CORR} 2"
	bash ${REPO}/photon_selection/run.sh ${BEAMTIME} sim || exit 1
	fill sim_final sim cent=${CELL_CLASSES}
	if [ ${SIMFILL} != ${WORK}/sim_final.root ]; then
		run "cp ${WORK}/sim_final.root ${SIMFILL}"
	fi
	snapshot sim
}

stage_tie() {
	[ "${DRY}" = 1 ] || [ -s ${SIMFILL} ] || fail "tie: no simulation fill ${SIMFILL}"
	run "rm -f ${CORR}/nonlinearity_sim.txt ${WORK}/escale_*_summary.root"
	if [ -z "${INITIAL_SET}" ]; then
		run "rm -f ${CORR}/nonlinearity.txt"
	fi
	snapshot before_tie
	local dataFill=${WORK}/tie_0.root
	if [ -z "${TIE_SMEAR}" ]; then
		fill tie_0 exp cent=${CELL_CLASSES}
	fi

	local pass
	for pass in $(seq 1 ${TIE_PASSES:-6}); do
		if [ -n "${TIE_SMEAR}" ]; then
			fill tie_smear_${pass} exp cent=${CELL_CLASSES} smear=${TIE_SMEAR}
			dataFill=${WORK}/tie_smear_${pass}.root
		fi
		local summary=${WORK}/escale_${pass}_summary.root
		if [ "${DRY}" = 1 ]; then
			fit "escale ${dataFill} ${SIMFILL} ${CORR} ${summary}"
		else
			local output=$(fit "escale ${dataFill} ${SIMFILL} ${CORR} ${summary}")
			echo "${output}" | grep "offset"
			[ -s ${CORR}/nonlinearity_sim.txt ] || fail "tie: no nonlinearity_sim.txt"
			local largest=$(echo "${output}" | largest_offset)
			if [ ${pass} -gt 1 ] && awk -v offset=${largest} 'BEGIN { exit !(offset < 0.003) }'; then
				log "tie: residual ${largest} < 0.3 % after $((pass - 1)) pass(es)"
				break
			fi
		fi
		run "cp ${CORR}/nonlinearity_sim.txt ${CORR}/nonlinearity.txt"
		log "tie pass ${pass}: nonlinearity.txt = simulation tie; relative cell iteration"
		local last=$(last_iteration)
		iterate $((last + 1)) $((last + 3)) rel
		dataFill=${WORK}/pi0_$(last_iteration).root
		if [ "${DRY}" = 1 ]; then
			break
		fi
	done
	snapshot tie
}

stage_final() {
	fill final exp cent=${CELL_CLASSES}
	fit "pi0 ${WORK}/final.root ${CORR} ${WORK}/final_summary.root check"
}


build_program ${HERE}
log "${stage}  (CORR ${CORR}, WORK ${WORK}, initial parameters ${INITIAL_SET:-none})"
stage_${stage}
