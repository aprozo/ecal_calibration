#!/bin/bash
# Photon selection: beta windows per cell, energy bin and beam-time period (virgo host shell).
#   bash photon_selection/run.sh <beam time> <exp|sim>
#   exp   beta_periods.txt from BETA_PERIOD_STARTS of the conf, fill without a beta cut, fit -> CORR/beta_windows.txt
#   sim   the same for the simulation trees (one period)                           -> CORR/beta_windows_sim.txt
#   DRY=1 print the commands only
# A photon is kept if |beta - mean| < 2 sigma of its cell, energy bin and period (pair_histograms/fillHistograms.cpp).
# Needs the starting tables in CORR (calibration/run.sh <beam time> start). Copy of CORR: WORK/history/photons.
usage() {
	sed -n '2,8p' $0
	exit 1
}
[ $# -eq 2 ] || usage
BEAMTIME=$1
sample=$2
HERE=$(cd $(dirname $0) && pwd)
. ${HERE}/../common/settings.sh || exit 1
[[ "${sample}" =~ ^(exp|sim)$ ]] || usage


# start of each beta-window period [day of year], one per line
write_periods() {
	run "printf '# beta-window periods: start of period 1, 2, ... [day of year]\n' > ${CORR}/beta_periods.txt"
	local periodStart
	for periodStart in ${BETA_PERIOD_STARTS}; do
		run "echo ${periodStart} >> ${CORR}/beta_periods.txt"
	done
}

# options of the fill: no beta cut; without an initial set also no other corrections
fill_options() {
	if [ ${sample} = exp ] && [ -z "${INITIAL_SET}" ]; then
		echo "beta=0 cells=0 time=0 nonlin=0"
	else
		echo "beta=0"
	fi
}

# batch fill into WORK/<name>.root
fill() {
	bash ${REPO}/pair_histograms/run.sh ${BEAMTIME} "$@" || exit 1
}


build_program ${HERE}
log "photon selection ${sample}  (CORR ${CORR}, WORK ${WORK})"
if [ ${sample} = exp ]; then
	fillName=start_beta
	simFlag=""
	write_periods
else
	fillName=sim_beta
	simFlag=1
fi
fill ${fillName} ${sample} $(fill_options)
run "in_container '${HERE}/betaWindows ${WORK}/${fillName}.root ${CORR} ${simFlag}'" || fail "beta windows ${sample} failed"
if [ ${sample} = exp ]; then
	run "rm -rf ${WORK}/history/photons && cp -r ${CORR} ${WORK}/history/photons"
fi
