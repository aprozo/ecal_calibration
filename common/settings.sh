# Beam-time settings, locations and shared helpers; sourced by run.sh and the step run.sh files.
#   BEAMTIME=<mar19|feb22|feb24|apr25> . common/settings.sh
REPO=$(cd $(dirname ${BASH_SOURCE[0]})/.. && pwd)
BEAMTIMES="mar19 feb22 feb24 apr25"

if [[ " ${BEAMTIMES} " != *" ${BEAMTIME} "* ]]; then
	echo "unknown beam time '${BEAMTIME}' (${BEAMTIMES})"
	return 1 2> /dev/null || exit 1
fi
. ${REPO}/beamtimes/${BEAMTIME}.conf

# software: Debian 12 container, HADES environment of the hydra version of the conf
SIF=/cvmfs/vae.gsi.de/vae25/containers/user_container-production.sif
DEFALL=/cvmfs/hadessoft.gsi.de/install/debian12/6.36.02/hydra2-${HYDRA_VERSION}/defall.sh

# locations (lustre: batch nodes do not mount /u)
LISTS=${REPO}/lists/${BEAMTIME}                    # dst/day_<ddd>.list, trees/data.list, trees/simulation.list
PARAMETERS=${PARAMETERS:-${REPO}/parameters/${BEAMTIME}}   # initial/<date>, results/<date> (each with latest)
CORR=${CORR:-${BASE}/calibration}                  # correction tables of the running calibration
WORK=${WORK:-${BASE}/calwork}                      # fills, fit summaries, history of the tables
SUB=${SUB:-${BASE}/sub}                            # job snapshots
OUT=${OUT:-${BASE}/parameters}                     # export: ${NAME}.root, ${NAME}/, qa/
EXP_TREES=${EXP_TREES:-${LISTS}/trees/data.list}           # data photon trees (parts)
SIM_TREES=${SIM_TREES:-${LISTS}/trees/simulation.list}     # simulation photon trees (parts)
SIMFILL=${SIMFILL:-${WORK}/sim_final.root}         # simulation fill of the energy-scale tie

# options of the data and simulation fills
DATA_FILL_OPTIONS="t0=${BEAM_RANGE% *} t1=${BEAM_RANGE#* } evsel=${EVENT_SEL} vz=${VZ_RANGE/ /,}"
SIM_FILL_OPTIONS="t0=0 t1=1 sim=1 vz=${VZ_RANGE/ /,} depth=${SIM_DEPTH:-0}"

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


# --- helpers ----------------------------------------------------------------------------------------------------------

# progress line
log() {
	echo "=== $(date +%H:%M) ${BEAMTIME} $*"
}

# stop with a message
fail() {
	echo "ERROR: $*"
	exit 1
}

# run a command string, or only print it with DRY=1
run() {
	if [ "${DRY}" = 1 ]; then
		echo "[dry] $1"
	else
		eval "$1"
	fi
}

# command string in the Debian 12 container with the HADES environment (directly if already inside one)
in_container() {
	local setup=". ${DEFALL} > /dev/null 2>&1"
	if [ -n "${APPTAINER_CONTAINER}${SINGULARITY_CONTAINER}" ]; then
		bash -c "${setup}; $1"
	else
		apptainer exec -B /cvmfs,/lustre,/u ${SIF} bash -c "${setup}; $1"
	fi
}

# wait until no job of this name is queued
wait_for_jobs() {
	if [ "${DRY}" = 1 ]; then
		echo "[dry] wait for jobs $1"
		return
	fi
	sleep 30
	while squeue -u ${USER} -h -n $1 | grep -q .; do
		sleep 60
	done
}

# build the program of a step folder with the hydra of this beam time (if missing or built with another version)
build_program() {
	local folder=$1
	local program=$(awk '/^APP_NAME/ { print $3 }' ${folder}/Makefile)
	local stamp=${folder}/build/hydra_version
	if [ -x ${folder}/${program} ] && [ "$(cat ${stamp} 2> /dev/null)" = "${HYDRA_VERSION}" ]; then
		return
	fi
	run "in_container 'cd ${folder} && make -s 2>&1 | grep -i \" error\"'"
	if [ "${DRY}" = 1 ]; then
		return
	fi
	[ -x ${folder}/${program} ] || fail "build of ${program} failed"
	echo ${HYDRA_VERSION} > ${stamp}
	log "built ${program} (hydra ${HYDRA_VERSION})"
}

# submit the jobs of FILELIST with the sendScript.sh of a step folder (its configuration comes from the environment)
submit_jobs() {
	local folder=$1
	if [ "${DRY}" = 1 ]; then
		echo "[dry] cd ${folder}; bash sendScript.sh   (jobs ${SBATCH_JOB_NAME}: ${PROGRAM} ${PAR5} ${PAR6} ${PAR7})"
		return
	fi
	mkdir -p ${OUTPUTDIR}
	export SLURM_SINGULARITY_CONTAINER=${SIF}
	(cd ${folder} && bash sendScript.sh > ${OUTPUTDIR}/sendScript.log 2>&1)
	tail -1 ${OUTPUTDIR}/sendScript.log
}

# hadd of the root files of a list file into one file (in the container)
merge_files() {
	local list=$1
	local target=$2
	run "in_container 'nice hadd -f -k -j 4 ${target} \$(cat ${list}) > /dev/null 2>&1'"
}
