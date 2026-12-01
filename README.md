# HADES ECAL calibration with the π⁰ peak

Calibrates the ECAL energy of one beam time with π⁰ → γγ and writes the result as one ToT curve per cell,
E = p0 + exp(p1 + p2·ToT). Beam times: `mar19` (Ag+Ag 1.58A GeV), `feb22` (p+p 4.5 GeV), `feb24` and `apr25`
(Au+Au 0.8A GeV).

## Quick start
On the virgo submit node (`ssh virgo`), in the host shell:
```bash
./run.sh feb24                 # whole chain
./run.sh feb24 tie             # one step
./run.sh feb24 from tie        # this step and the following ones
DRY=1 ./run.sh feb24           # only print what would run
```
The whole chain takes several hours, so start it with `nohup ./run.sh feb24 > feb24.log 2>&1 &`.
The programs are compiled by the first step and run in the Debian 12 container; batch jobs go to slurm.
Any failing program, fit or merge stops the chain with `ERROR: ...`.

## Steps
| step | what it does |
|---|---|
| `build` | compiles the programs with the hydra version of the beam time |
| `trees` | photon trees from the DSTs (batch) |
| `start` | starting tables, multiplicity classes, dead and hot cells |
| `photons` | β window of photons per cell, energy bin and period |
| `cells` | π⁰ factor per cell, iterated until stable |
| `timedep` | energy scale of each sector versus beam time |
| `sim` | the same trees, tables and histograms for the simulation |
| `tie` | non-linearity: π⁰ peak of the data tied to the simulated one |
| `final` | check with all corrections |
| `export` | ToT curves and tables as text and ROOT file |
| `qa` | control plots, `qa_summary.pdf` |
| `save` | copies the result into `parameters/<beam time>/` |

## Where things are
```
run.sh                  the chain
beamtimes/<bt>.conf     settings of a beam time
common/settings.sh      defaults of all settings, paths, shell helpers
lists/<bt>/             DST lists per day, lists of the photon trees
photon_trees/           DST -> photon tree (batch)
pair_histograms/        photon trees -> pair mass histograms (batch)
photon_selection/       β windows
calibration/            fits: cell factors, time dependence, non-linearity
export/                 tables, ROOT file, QA plots
parameters/<bt>/results/latest   the calibration to use
parameters/<bt>/initial/latest   starting point of the next run
```
Every step folder has its own `run.sh` (usage in its first lines) and can be called by hand.
Job outputs go to `/lustre/hades/user/$USER/ecal_calibration/<bt>` (`BASE`): trees, `calwork/` (histograms, fit
summaries), `calibration/` (tables in use), `parameters/` (export and QA).

## Result
`parameters/<bt>/results/latest/`:

| file | content |
|---|---|
| `tot_curves.txt` | p0, p1, p2 per cell, π⁰ factor included |
| `tot_curves_periods.txt` | mar19: curves per gain period |
| `time_dependence_sector.txt` | sector scale versus beam time, multiplies the cluster energy |
| `nonlinearity.txt` | f(E), multiplies the cluster energy |
| `photon_selection/beta_windows.txt` | β window per cell, energy bin and period |
| `pi0_cell_factors.txt` | π⁰ factor per cell alone |
| `cell_status.txt` | dead and hot cells, for information (no cell is excluded) |
| `hydra/EmcCalPar_*.txt` | HEmcCalPar ASCII with the cell factors, for a DST production |
| `<name>.root` | the same tables as histograms |

Cells are numbered as in HEmcCalPar: sector 0–5, position 0–162.

## Settings
`beamtimes/<bt>.conf` holds what differs between beam times: hydra version, parameter file, event selection
(`EVENT_BITS`, bit names of `hparticledef.h`), target range, beam days, β periods and the simulation.
Everything else (iteration limits, tolerances, job sizes) has a default with its unit in `common/settings.sh`;
a conf can override any of them.

For a test on a few files, set in the environment: `BASE=<dir>` (outputs), `EXP_TREES=<list>`, `SIM_TREES=<list>`,
`PARAMETERS=<dir>` (where `save` writes). `INITIAL_PARAMETERS=none` starts from scratch instead of
`parameters/<bt>/initial/latest`.

## Method
- Photons: neutral clusters with E > 100 MeV inside the β window; pairs with an opening angle above 8°;
  background from mixed events.
- Cell factors: c → c·m(π⁰)/m(cell) until the median change is below 0.2 %. Cells without a stable fit get the
  median of their row or sector.
- Time dependence: π⁰ peak per sector in time bins, relative to the sector mean.
- Non-linearity: the π⁰ peak in bins of the two photon energies is compared with true pairs of the simulation
  and the energy scale is corrected until they agree within 0.3 %.
- Simulation: SMASH. mar19 uses the trees of the Ag+Ag analysis, feb22 the official p+p production, feb24 the
  existing feb24 DSTs. apr25 has no simulation of its own and uses the feb24 one.

## Notes
- mar19 is built with hydra 7.3, the others with 7.4, and they share the build folders: run one beam time at a time.
- The tree step is skipped while `lists/<bt>/trees/data.list` exists; remove the list to remake the trees.
