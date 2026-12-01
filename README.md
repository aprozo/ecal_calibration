# ECAL π⁰-peak calibration (mar19, feb22, feb24, apr25)

Iterative π⁰ → γγ calibration of the HADES ECAL for one beam time: per-cell π⁰ factors, sector time scale and a
non-linearity tied to the simulated true pairs; exported as per-cell ToT curves E = p0 + exp(p1 + p2·ToT) with the
factors folded in (ROOT file + text tables).

## Run (virgo host shell)
```bash
./run.sh mar19                         # all steps (long: nohup ./run.sh mar19 > mar19.log 2>&1 &)
./run.sh mar19 tie                     # one step
./run.sh mar19 from tie                # that step and all after it
DRY=1 ./run.sh mar19                   # print the commands only
```
Steps: `build trees start photons cells timedep sim tie final export qa save` (one line each at the top of `run.sh`).
Every step folder has a `run.sh` with its usage at the top, callable by hand, e.g.
```bash
bash photon_trees/run.sh mar19 exp test               # one DST, 500 events, one batch job
bash pair_histograms/run.sh mar19 check exp cent=2,7  # one fill -> <BASE>/calwork/check.root
bash photon_selection/run.sh mar19 exp                # beta windows of the data (sim: of the simulation)
bash calibration/run.sh mar19 cells                   # pi0 cell iterations
bash export/run.sh mar19 qa                           # QA plots
```
Overrides (environment): `INITIAL_PARAMETERS=<beam time> | <path to a set> | none` (starting tables, default
`parameters/<beam time>/initial/latest`); for tests `BASE=<lustre dir>` (outputs), `EXP_TREES=<list>`, `SIM_TREES=<list>`
(fills on a few parts), `PARAMETERS=<dir>` (save), `SIM_FILL=<file>`; `ALLOW_MISSING=1` (merge trees with jobs missing).
A failing program, fit or merge stops the step with `ERROR: ...`.
Beam times with different hydra versions (mar19 7.3, others 7.4) share the program builds: run them one after the other.

## Layout
- `beamtimes/<bt>.conf`: `EXPORT_NAME`, `HYDRA_VERSION`, `HYDRA_PARAM_FILE` (base HEmcCalPar) or `TOT_BASE_FILE` +
  `TOT_GAIN_PERIODS_FILE` (mar19), trees (`DST_STRIDE`, `DSTS_PER_JOB`, `JOBS_PER_PART`, `TREE_EVENT_BITS`), selection
  (`EVENT_BITS`, `VERTEX_Z_MM`, `BEAM_DAYS`, `BETA_PERIOD_STARTS`, `MULT_CLASSES`, `SOFT_CELL_ALPHA`, `CELL_THRESHOLD_MEV`),
  simulation (`SIM_DEPTH_FRACTION`, `SIM_DST_DIR` + `SIM_DST_PATTERN` + `SIM_DST_MAX` + `SIM_DSTS_PER_JOB`, or
  `SIM_CONVERT_LIST` + `SIM_TREES_PER_JOB`). Event bits by name (`TRIGGER VertexClust ...`, hparticledef.h).
- `common/`: `settings.sh` (defaults with units: iterations, tolerances, job sizes, cell settings; locations; bash
  helpers), `PhotonTree.h`, `CalibrationTools.h`, `BeamTime.h`.
- `lists/<bt>/dst/day_<ddd>.list` (DSTs), `lists/<bt>/trees/data.list`, `simulation.list` (mar19, feb22: written by the
  tree step; feb24, apr25: point to the existing trees under `auau800/<bt>` and the SMASH trees under
  `auau800/eta_peak_study`, the apr25 list a copy of feb24).
- `photon_trees/` (`makePhotonTrees`, batch), `pair_histograms/` (`fillHistograms`, batch), `photon_selection/` (`betaWindows`: β windows per cell × energy × period, `BETA_PERIOD_STARTS` of the conf → `beta_windows.txt`), `calibration/`
  (`calibration`: fit steps), `export/` (`exportCalibration`: HEmcCalPar ASCII, tables, QA). Batch folders hold the
  HADES `sendScript.sh` / `jobScript_SL.sh`; each folder has its `Makefile`.
- `parameters/<bt>/initial/<date>/` + `latest`: starting tables (π⁰ factors, sector time scale, non-linearity; soft-cell
  settings always from the conf). `parameters/<bt>/results/<date>/` + `latest`: exported tables, ROOT file and `qa_summary.pdf` of a finished
  run (files above 1 MB stay on lustre). Both written by the step `save`.

## Outputs on lustre (`BASE` of the conf)
`calibration/` (tables of the running calibration), `calwork/` (fills, fit summaries, `history/<stage>`), `trees_*`,
`sub/` (job snapshots), `parameters/<EXPORT_NAME>.root` and `<EXPORT_NAME>/`: ToT curves `hToTPar0..2` / `tot_curves.txt` (per
HEmcCalPar version, or mar19 per gain period: `tot_curves_periods.txt`), `hSectorTimeScale_sec<s>` /
`time_dependence_sector.txt`, `gNonlinearity` / `nonlinearity.txt`, `hCellStatus` / `cell_status.txt` (information only,
no cell is excluded), mar19 `cell_energy.txt` (soft-cell α, cell threshold); QA in `parameters/qa/`.

## Method
Photons: event selection of the conf, no RPC match, EMC match quality > 5, β window per cell × energy × period,
E > 100 MeV, opening angle > 8°; mixed events per (multiplicity, vertex, photon multiplicity). Cell factors:
c → c·m_π⁰/m_cell until the median |change| < 0.2 % (`CELL_TOLERANCE`; relative when starting from initial parameters); cells without a
stable fit get the row median of the sector, else the sector median. Sector time scale in 29-min bins merged to 0.3 MeV.
Energy scale: π⁰ peak per (E_min, E_max) tied to the simulated true pairs, each pass followed by a relative cell
iteration, until |d(E)| < 0.3 % (`TIE_TOLERANCE`, at most `TIE_PASSES` = 6); without a simulation the chain stops at `sim`.
Simulations: mar19 the simulation of the Ag+Ag analysis (official gen6 SMASH events, DSTs with the data ECAL cluster
finder, shower depth added; its photon trees converted), feb24/apr25 the existing feb24 SMASH DSTs (hydra-default cluster finder, as the data),
feb22 the official gen4 SMASH p+p production. mar19 cell energies from the lepton ToT calibration of the Ag+Ag analysis
with its gain periods, soft-cell α = 0.15.

## Renamed keys (old → new)
`NAME` → `EXPORT_NAME`, `PARAMS` → `HYDRA_PARAM_FILE`, `STRIDE`/`FILES_PER_JOB`/`PART_JOBS` → `DST_STRIDE`/`DSTS_PER_JOB`/
`JOBS_PER_PART`, `SIM_FILES_PER_JOB`/`SIM_CONVERT_PER` → `SIM_DSTS_PER_JOB`/`SIM_TREES_PER_JOB`, `SIMLIST` →
`SIM_DST_DIR` + `SIM_DST_PATTERN` + `SIM_DST_MAX`, `SIMFILL` → `SIM_FILL`, `TREES` → `EXP_TREES`/`SIM_TREES`, `VZ_RANGE` →
`VERTEX_Z_MM`, `BEAM_RANGE` → `BEAM_DAYS`, `BETA_PERIODS` → `BETA_PERIOD_STARTS`, `CELL_CLASSES=2,7` → `MULT_CLASSES="2 7"`,
`SIM_DEPTH` → `SIM_DEPTH_FRACTION`, `LOW_CELL_ALPHA`/`CELL_THRESHOLD` → `SOFT_CELL_ALPHA`/`CELL_THRESHOLD_MEV`,
`TOT_BASE`/`TOT_BASE_PERIODS` → `TOT_BASE_FILE`/`TOT_GAIN_PERIODS_FILE`, `TREE_KEEP`/`EVENT_SEL` (hex) →
`TREE_EVENT_BITS`/`EVENT_BITS` (bit names). `BASE` defaults to `/lustre/hades/user/$USER/ecal_calibration/<bt>`.
