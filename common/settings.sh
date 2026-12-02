# Settings of one beam time and shared shell helpers.
#   BEAMTIME=<mar19|feb22|feb24|apr25> . common/settings.sh
# The conf of the beam time is read first; the defaults below fill what it does not set.
REPO=$(cd $(dirname ${BASH_SOURCE[0]})/.. && pwd)
BEAMTIMES="mar19 feb22 feb24 apr25"

if [[ " ${BEAMTIMES} " != *" ${BEAMTIME} "* ]]; then
	echo "unknown beam time '${BEAMTIME}' (${BEAMTIMES})"
	return 1 2> /dev/null || exit 1
fi
. ${REPO}/beamtimes/${BEAMTIME}.conf


# defaults

# photon trees
DST_STRIDE=${DST_STRIDE:-1}                          # every DST_STRIDE-th DST of lists/<bt>/dst
DSTS_PER_JOB=${DSTS_PER_JOB:-5}                      # data DSTs per tree job
JOBS_PER_PART=${JOBS_PER_PART:-5}                    # tree-job outputs merged into one part
SIM_DSTS_PER_JOB=${SIM_DSTS_PER_JOB:-${DSTS_PER_JOB}}   # simulation DSTs per tree job
SIM_TREES_PER_JOB=${SIM_TREES_PER_JOB:-10}           # converted simulation photon trees per job (SIM_CONVERT_LIST)
LEPTON_DSTS_PER_JOB=${LEPTON_DSTS_PER_JOB:-40}         # DSTs per lepton-tree job (every DST is read)
LEPTON_JOBS_PER_PART=${LEPTON_JOBS_PER_PART:-20}       # lepton-tree job outputs merged into one part
TREE_EVENT_BITS=${TREE_EVENT_BITS:-"TRIGGER VertexClust START"}   # events stored in the data trees (bit names below)

# photon energy
PHOTON_ENERGY_MIN_MEV=${PHOTON_ENERGY_MIN_MEV:-100}  # lowest photon energy of the pairs [MeV]
SOFT_CELL_ALPHA=${SOFT_CELL_ALPHA:-0}                # non-leading data cells below 150 MeV: E*(1 - alpha*(1 - E/150))
CELL_THRESHOLD_MEV=${CELL_THRESHOLD_MEV:-10}         # non-leading cells (data and simulation) below this energy dropped [MeV]
SIM_DEPTH_FRACTION=${SIM_DEPTH_FRACTION:-0}          # simulation: cluster moved along the cell axis by this fraction of the shower depth

# fills and iterations
MULT_CLASSES=${MULT_CLASSES:-"2 7"}                  # multiplicity classes of the cell, tie and check fills: first last
                                                     # (inclusive deciles, 0 = highest multiplicity)
CELL_TOLERANCE=${CELL_TOLERANCE:-0.002}              # pi0 cell iterations converged: median |relative change| below
CELL_ITERATIONS=${CELL_ITERATIONS:-8}                # at most, step cells
TIMEDEP_CELL_ITERATIONS=${TIMEDEP_CELL_ITERATIONS:-"6 4"}   # at most, after the first and the second time-dependence fit
TIE_PASSES=${TIE_PASSES:-6}                          # energy-scale tie: at most
TIE_TOLERANCE=${TIE_TOLERANCE:-0.003}                # tie converged: largest |d(E)| (relative data/simulation peak offset) below
TIE_CELL_ITERATIONS=${TIE_CELL_ITERATIONS:-3}        # at most, relative cell iterations after each tie pass
# tie on histograms of the analysis that uses the calibration (data file, simulation file); empty: own fills
TIE_DATA_HISTS=${TIE_DATA_HISTS:-}
TIE_SIM_HISTS=${TIE_SIM_HISTS:-}

# simulation: clusters with an RPC hit in time dropped, as the data trees drop RPC-matched clusters
SIM_RPC_VETO_NS=${SIM_RPC_VETO_NS:-2}                # half width of the window [ns] (0: off)
SIM_RPC_VETO_CENTRE_NS=${SIM_RPC_VETO_CENTRE_NS:--0.1}   # centre of the window [ns]
JOB_POLL_SECONDS=${JOB_POLL_SECONDS:-60}             # squeue poll interval while waiting for jobs [s]

# test (./run.sh <bt> test): tree parts taken, evenly spaced, from the lists of the beam time
TEST_DATA_PARTS=${TEST_DATA_PARTS:-40}
TEST_SIM_PARTS=${TEST_SIM_PARTS:-10}
TEST_LEPTON_PARTS=${TEST_LEPTON_PARTS:-20}

# keys every conf sets
for key in EXPORT_NAME HYDRA_VERSION DSTS_PER_JOB EVENT_BITS VERTEX_Z_MM BEAM_DAYS BETA_PERIOD_STARTS SIM_DEPTH_FRACTION; do
	if [ -z "${!key}" ]; then
		echo "beamtimes/${BEAMTIME}.conf: ${key} not set"
		return 1 2> /dev/null || exit 1
	fi
done


# event-selection bits (hparticledef.h, Particle::eEventSelect)
declare -gA EVENT_BIT=([VertexClust]=0x1 [VertexCand]=0x2 [START]=0x4 [NoPileUpSTART]=0x8 [NoFlashMDC]=0x40 [TRIGGER]=0x400
                       [NoVETO]=0x1000 [STARTVETO]=0x2000 [STARTMETA]=0x4000 [NoSTART]=0x10000)

# bit names -> hexadecimal mask in the variable named by the second argument; unknown name: error
event_mask() {
	local names=$1
	local variable=$2
	local mask=0
	local name
	for name in ${names}; do
		if [ -z "${EVENT_BIT[${name}]}" ]; then
			echo "unknown event bit '${name}' (${!EVENT_BIT[*]})"
			return 1
		fi
		mask=$((mask | EVENT_BIT[${name}]))
	done
	printf -v ${variable} '0x%x' ${mask}
}

event_mask "${TREE_EVENT_BITS}" TREE_EVENT_MASK || return 1 2> /dev/null || exit 1
event_mask "${EVENT_BITS}" EVENT_MASK || return 1 2> /dev/null || exit 1


# software and locations

# HADES environment of the hydra version of the conf (cvmfs defall.sh, Debian 12, ROOT 6.36.02)
DEFALL=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-${HYDRA_VERSION}/defall.sh

# locations (lustre: batch nodes do not mount /u)
BASE=${BASE:-/lustre/hades/user/${USER}/ecal_calibration/${BEAMTIME}}   # outputs of the beam time
LISTS=${LISTS:-${REPO}/lists/${BEAMTIME}}                    # dst/day_<ddd>.list, trees/data.list, trees/simulation.list
PARAMETERS=${PARAMETERS:-${REPO}/parameters/${BEAMTIME}}   # initial/<date>, results/<date> (each with latest)
CORR=${CORR:-${BASE}/calibration}                  # correction tables of the running calibration
WORK=${WORK:-${BASE}/calwork}                      # fills, fit summaries, history of the tables
SUB=${SUB:-${BASE}/sub}                            # job snapshots
OUT=${OUT:-${BASE}/parameters}                     # export: ${EXPORT_NAME}.root, ${EXPORT_NAME}/, qa/
EXP_TREES=${EXP_TREES:-${LISTS}/trees/data.list}           # data photon trees (parts)
SIM_TREES=${SIM_TREES:-${LISTS}/trees/simulation.list}     # simulation photon trees (parts)
LEP_TREES=${LEP_TREES:-${LISTS}/trees/leptons.list}        # lepton trees (parts)
SIM_FILL=${SIM_FILL:-${WORK}/sim_final.root}       # simulation fill of the energy-scale tie

# options of the data and simulation fills (pair_histograms/fillHistograms.cpp)
DATA_FILL_OPTIONS="t0=${BEAM_DAYS% *} t1=${BEAM_DAYS#* } evsel=${EVENT_MASK} vz=${VERTEX_Z_MM/ /,} emin=${PHOTON_ENERGY_MIN_MEV}"
SIM_FILL_OPTIONS="t0=0 t1=1 sim=1 vz=${VERTEX_Z_MM/ /,} depth=${SIM_DEPTH_FRACTION} emin=${PHOTON_ENERGY_MIN_MEV} rpcveto=${SIM_RPC_VETO_NS},${SIM_RPC_VETO_CENTRE_NS}"
MULT_CLASS_OPTION="cent=${MULT_CLASSES/ /,}"

# starting tables: <beam time> (its latest saved set) | <path to a set> | none
INITIAL_PARAMETERS=${INITIAL_PARAMETERS:-${BEAMTIME}}
INITIAL_SET=""
if [[ " ${BEAMTIMES} " == *" ${INITIAL_PARAMETERS} "* ]]; then
	if [ -d ${REPO}/parameters/${INITIAL_PARAMETERS}/initial/latest ]; then
		INITIAL_SET=${REPO}/parameters/${INITIAL_PARAMETERS}/initial/latest
	fi
elif [ "${INITIAL_PARAMETERS}" != none ]; then
	INITIAL_SET=${INITIAL_PARAMETERS}
fi


# helpers

# progress line
log() {
	echo "=== $(date +%H:%M) ${BEAMTIME} $*"
}

# stop with a message
fail() {
	echo "ERROR: $*"
	exit 1
}

# run a command string, or only print it with DRY=1; returns its exit status
run() {
	if [ "${DRY}" = 1 ]; then
		echo "[dry] $1"
	else
		eval "$1"
	fi
}

# command string with the HADES environment; pipefail: a program piped into a filter keeps its own exit status
with_hydra() {
	bash -c ". ${DEFALL} > /dev/null 2>&1; set -o pipefail; $1"
}

# wait until no job of this name is queued; a failing squeue is retried (stop after 30 failures in a row)
wait_for_jobs() {
	local jobName=$1
	if [ "${DRY}" = 1 ]; then
		echo "[dry] wait for jobs ${jobName}"
		return
	fi
	local failures=0
	local queued
	sleep $((JOB_POLL_SECONDS / 2))
	while true; do
		if queued=$(squeue -u ${USER} -h -n ${jobName}); then
			failures=0
			if [ -z "${queued}" ]; then
				return
			fi
		else
			failures=$((failures + 1))
			if [ ${failures} -ge 30 ]; then
				fail "squeue failed ${failures} times in a row (jobs ${jobName})"
			fi
		fi
		sleep ${JOB_POLL_SECONDS}
	done
}

# build the program of a step folder with the hydra of this beam time: if missing, built with another version
# or older than a source file
build_program() {
	local folder=$1
	local program=$(awk '/^APP_NAME/ { print $3 }' ${folder}/Makefile)
	local stamp=${folder}/build/hydra_version
	if [ -x ${folder}/${program} ] && [ "$(cat ${stamp} 2> /dev/null)" = "${HYDRA_VERSION}" ]; then
		local newer=$(find ${folder} ${REPO}/common -maxdepth 1 \( -name '*.cpp' -o -name '*.cc' -o -name '*.h' \) -newer ${folder}/${program} | head -1)
		if [ -z "${newer}" ]; then
			return
		fi
	fi
	run "rm -f ${folder}/${program} ${stamp}"
	run "with_hydra 'cd ${folder} && make -s 2>&1 | grep -i \" error\"; test -x ${folder}/${program}'" ||
		fail "build of ${program} failed (hydra ${HYDRA_VERSION})"
	if [ "${DRY}" = 1 ]; then
		return
	fi
	echo ${HYDRA_VERSION} > ${stamp}
	log "built ${program} (hydra ${HYDRA_VERSION})"
}

# submit the jobs of FILELIST with the sendScript.sh of a step folder (configuration in the environment)
submit_jobs() {
	local folder=$1
	if [ "${DRY}" = 1 ]; then
		echo "[dry] cd ${folder}; bash sendScript.sh   (jobs ${SBATCH_JOB_NAME}: ${PROGRAM} ${PAR5} ${PAR6} ${PAR7})"
		return
	fi
	mkdir -p ${OUTPUTDIR}
	(cd ${folder} && bash sendScript.sh > ${OUTPUTDIR}/sendScript.log 2>&1)
	tail -1 ${OUTPUTDIR}/sendScript.log
}

# hadd of the root files of a list file into one file; the target is removed first
merge_files() {
	local list=$1
	local target=$2
	run "rm -f ${target}"
	run "with_hydra 'nice hadd -f -k -j 4 ${target} \$(cat ${list}) > /dev/null 2>&1'"
}
