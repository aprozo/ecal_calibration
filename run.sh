#!/bin/bash
# ECAL pi0-peak calibration of one beam time (on vae25).
#   ./run.sh <beam time>                 all steps
#   ./run.sh <beam time> <step>          one step
#   ./run.sh <beam time> from <step>     that step and all after it
#   ./run.sh <beam time> status          outputs of each step and their time (read only)
#   ./run.sh <beam time> test            whole chain on a few tree parts into <BASE>_test (common/test_chain.sh)
#   DRY=1 ./run.sh ...                   print the commands only
# beam time: mar19 | feb22 | feb24 | apr25 (settings: beamtimes/<beam time>.conf)
# Steps:
#   build     compile the six programs with the hydra of the beam time
#   trees     data photon trees from the DSTs (batch)                             photon_trees/run.sh
#   leptons   lepton trees (batch), cell ToT curves; if TOT_FROM_LEPTONS=1        lepton_trees, calibration
#   start     starting tables, multiplicity classes, cell status                  calibration/run.sh
#   photons   photon selection: beta windows per cell, energy and period          photon_selection/run.sh
#   cells     pi0 cell iterations
#   timedep   sector time dependence
#   sim       simulation trees (batch), simulation tables, beta windows and fill  photon_trees, calibration
#   tie       non-linearity tied to the simulated true pairs
#   final     validation fill with all corrections
#   export    exported tables and ROOT file on lustre                             export/run.sh
#   qa        QA plots
#   save      results and starting tables into parameters/<beam time>/
STEPS="build trees leptons start photons cells timedep sim tie final export qa save"
PROGRAM_FOLDERS="photon_trees lepton_trees pair_histograms photon_selection calibration export"
REPO=$(cd $(dirname $0) && pwd)

usage() {
	sed -n '2,24p' $0
	exit 1
}

# steps to run: all, one, or from one on
select_steps() {
	local first=$1
	local step
	local selected=""
	for step in ${STEPS}; do
		if [ "${step}" = "${first}" ] || [ -n "${selected}" ]; then
			selected="${selected} ${step}"
		fi
	done
	echo ${selected}
}

# commands of one step
run_step() {
	case $1 in
	build)
		for folder in ${PROGRAM_FOLDERS}; do
			(BEAMTIME=${BEAMTIME}; . ${REPO}/common/settings.sh && build_program ${REPO}/${folder}) || exit 1
		done ;;
	trees)
		bash ${REPO}/photon_trees/run.sh ${BEAMTIME} exp ;;
	photons)
		bash ${REPO}/photon_selection/run.sh ${BEAMTIME} exp ;;
	leptons)
		if (BEAMTIME=${BEAMTIME}; . ${REPO}/common/settings.sh && [ "${TOT_FROM_LEPTONS}" = 1 ]); then
			bash ${REPO}/lepton_trees/run.sh ${BEAMTIME} || exit 1
		fi
		bash ${REPO}/calibration/run.sh ${BEAMTIME} leptons ;;
	start|cells|timedep|tie|final)
		bash ${REPO}/calibration/run.sh ${BEAMTIME} $1 ;;
	sim)
		bash ${REPO}/photon_trees/run.sh ${BEAMTIME} sim &&
		bash ${REPO}/calibration/run.sh ${BEAMTIME} sim ;;
	export|qa|save)
		bash ${REPO}/export/run.sh ${BEAMTIME} $1 ;;
	esac
}


[ $# -ge 1 ] || usage
BEAMTIME=$1
case "$2" in
"")
	todo=${STEPS} ;;
from)
	todo=$(select_steps $3) ;;
status)
	(. ${REPO}/common/settings.sh && . ${REPO}/common/status.sh && show_status)
	exit ;;
test)
	(. ${REPO}/common/settings.sh && . ${REPO}/common/test_chain.sh && run_test)
	exit ;;
*)
	todo=$2
	[[ " ${STEPS} " == *" $2 "* ]] || todo="" ;;
esac
[ -n "${todo}" ] || usage

for step in ${todo}; do
	echo "=== $(date +%H:%M) ${BEAMTIME} step ${step}"
	run_step ${step} || exit 1
done
echo "=== $(date +%H:%M) ${BEAMTIME} done: ${todo}"
