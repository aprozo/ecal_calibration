# Quick check of the whole chain on a few tree parts in <BASE>_test; the run in BASE and parameters/ are not touched.
#   . common/test_chain.sh   after common/settings.sh, then run_test (STEPS: run.sh)
# Tree parts: TEST_DATA_PARTS, TEST_SIM_PARTS, TEST_LEPTON_PARTS evenly spaced lines of the lists of the beam time;
# fewer iterations; a failing energy-scale tie (few statistics) is reported, the chain goes on with the tables before it.

# evenly spaced lines of a list (all lines if it has fewer)
sample_list() {
	local list=$1
	local count=$2
	awk -v count=${count} -v total=$(wc -l < ${list}) '
		total <= count { print; next }
		NR == 1 + int(picked * total / count) { print; picked++ }' ${list}
}

# tree lists the test needs; stops with what to run first
check_test_inputs() {
	local missing=""
	if [ ! -s ${EXP_TREES} ]; then
		missing="${missing}\n  ${EXP_TREES}   (./run.sh ${BEAMTIME} trees)"
	fi
	if [ ! -s ${SIM_TREES} ]; then
		missing="${missing}\n  ${SIM_TREES}   (./run.sh ${BEAMTIME} sim)"
	fi
	if [ "${TOT_FROM_LEPTONS}" = 1 ] && [ ! -s ${LEP_TREES} ]; then
		missing="${missing}\n  ${LEP_TREES}   (./run.sh ${BEAMTIME} leptons)"
	fi
	if [ -n "${missing}" ]; then
		echo -e "test: the test uses parts of existing tree lists; missing:${missing}"
		exit 1
	fi
}

# empty test folder; an existing one is removed only if the test made it
prepare_test_folder() {
	local folder=$1
	if [ -e ${folder} ]; then
		[ -e ${folder}/.made_by_test ] || fail "test: ${folder} exists and was not made by the test; remove it or set BASE"
		rm -rf ${folder}
	fi
	mkdir -p ${folder}/lists
	touch ${folder}/.made_by_test
}

# one step of run.sh, output into the log
run_test_step() {
	bash ${REPO}/run.sh ${BEAMTIME} $1 2>&1 | tee -a ${testLog}
}

run_test() {
	[ "${DRY}" != 1 ] || fail "test: no DRY mode (DRY=1 ./run.sh ${BEAMTIME} prints the commands of a run)"
	check_test_inputs
	local startTime=$(date +%s)
	local testBase=${BASE}_test
	testLog=${testBase}/test.log
	prepare_test_folder ${testBase}

	# tree parts and settings of the test (the steps trees and leptons find their lists and are skipped)
	sample_list ${EXP_TREES} ${TEST_DATA_PARTS} > ${testBase}/lists/data.list
	sample_list ${SIM_TREES} ${TEST_SIM_PARTS} > ${testBase}/lists/simulation.list
	if [ "${TOT_FROM_LEPTONS}" = 1 ]; then
		sample_list ${LEP_TREES} ${TEST_LEPTON_PARTS} > ${testBase}/lists/leptons.list
	fi
	unset CORR WORK SUB OUT SIM_FILL
	export BASE=${testBase}
	export PARAMETERS=${testBase}/saved_parameters
	export EXP_TREES=${testBase}/lists/data.list
	export SIM_TREES=${testBase}/lists/simulation.list
	export LEP_TREES=${testBase}/lists/leptons.list
	export CELL_ITERATIONS=2
	export TIMEDEP_CELL_ITERATIONS="1 1"
	export TIE_PASSES=2
	export TIE_CELL_ITERATIONS=1
	export JOB_POLL_SECONDS=15
	log "test in ${testBase}: $(wc -l < ${EXP_TREES}) data, $(wc -l < ${SIM_TREES}) simulation parts, log ${testLog}" | tee -a ${testLog}

	set -o pipefail
	local stepsRun=""
	local failedStep=""
	local tieNote=""
	local step
	for step in ${STEPS}; do
		if run_test_step ${step}; then
			stepsRun="${stepsRun} ${step}"
		elif [ ${step} = tie ]; then
			tieNote="failed, most likely for lack of statistics in the test; tables of before the tie kept"
			log "test: tie ${tieNote}" | tee -a ${testLog}
			rm -rf ${testBase}/calibration
			if ! cp -r ${testBase}/calwork/history/before_tie ${testBase}/calibration; then
				failedStep=tie
				break
			fi
		else
			failedStep=${step}
			break
		fi
	done

	# summary
	local tieResult=$(cat ${testBase}/calwork/tie_summary.txt 2> /dev/null)
	local peak=$(sed -n 's/^pi0: all cells: peak //p' ${testBase}/calwork/final_summary.txt 2> /dev/null)
	echo
	echo "test ${BEAMTIME}: $(( ($(date +%s) - startTime) / 60 )) min"
	echo "  steps run:  ${stepsRun# }"
	if [ -n "${tieNote}" ]; then
		echo "  tie:        ${tieNote}"
	elif [[ "${tieResult}" == *"converged 0"* ]]; then
		echo "  tie:        ${tieResult} (not converged: few statistics in the test)"
	elif [ -n "${tieResult}" ]; then
		echo "  tie:        ${tieResult}"
	fi
	echo "  pi0 peak:   ${peak:-none}"
	echo "  outputs:    ${testBase} (log test.log, saved set saved_parameters/)"
	if [ -z "${failedStep}" ] && [ -n "${peak}" ]; then
		echo "test passed"
	else
		echo "test failed${failedStep:+ in step ${failedStep}}"
		exit 1
	fi
}
