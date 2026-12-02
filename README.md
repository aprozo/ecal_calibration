# HADES ECAL calibration with the π⁰ peak

Energy calibration of the ECAL with π⁰ → γγ, one ToT curve per cell, E = p0 + exp(p1 + p2·ToT).
Beam times: `mar19` (Ag+Ag 1.58A and 1.23A GeV), `feb22` (p+p 4.5 GeV), `feb24` and `apr25` (Au+Au 0.8A GeV).

## Usage
On vae25:
```bash
./run.sh feb24                 # all steps
./run.sh feb24 tie             # one step
./run.sh feb24 from tie        # this step and the following ones
./run.sh feb24 status          # outputs of each step and their time
./run.sh feb24 test            # whole chain on a few tree parts into BASE_test
DRY=1 ./run.sh feb24           # print the commands only
```
Each step folder has its own `run.sh` (usage in its first lines).

## Steps
| step | |
|---|---|
| `build` | compile the programs with the hydra version of the beam time |
| `trees` | photon trees from the DSTs (batch) |
| `leptons` | if the conf sets `TOT_FROM_LEPTONS=1`: lepton trees from every DST (`lepton_trees`, batch), ToT curve of each cell from the identified leptons |
| `start` | starting tables, multiplicity classes, dead and hot cells |
| `photons` | β window of photons per cell, energy bin and period |
| `cells` | π⁰ factor per cell, iterated |
| `timedep` | energy scale of each sector vs beam time |
| `sim` | trees, tables and fill of the simulation |
| `tie` | non-linearity: π⁰ peak of the data tied to the simulated one |
| `final` | fill with all corrections |
| `export` | ToT curves and tables as text and ROOT file |
| `qa` | control plots, `qa_summary.pdf` |
| `save` | copy of the result into `parameters/<bt>/` |

## Output
On lustre, `/lustre/hades/user/$USER/ecal_calibration/<bt>` (`BASE`): trees, `calwork/` (fills, fit summaries),
`calibration/` (current tables), `parameters/` (export, QA).
Lepton trees: list `lists/<bt>/trees/leptons.list`, files in `BASE/trees_lep/parts`; the ToT fit writes
`BASE/calwork/leptons/tot_base.txt`, `tot_base_periods_orig.txt` and `summary.root`.

`parameters/<bt>/results/latest/`:

| file | |
|---|---|
| `tot_curves.txt` | p0 p1 p2 of E = p0 + exp(p1 + p2·ToT) per cell |
| `tot_curves_periods.txt` | mar19: p0 p1 p2 per gain period |
| `time_dependence_sector.txt` | sector scale vs beam time (factor on the cluster energy) |
| `nonlinearity.txt` | f(E) (factor on the cluster energy) |
| `photon_selection/beta_windows.txt` | β window per cell, energy bin and period |
| `pi0_cell_factors.txt` | π⁰ factor per cell |
| `cell_status.txt` | dead and hot cells (not used in the calibration) |
| `hydra/EmcCalPar_*.txt` | HEmcCalPar ASCII with the cell factors |
| `<name>.root` | the same tables as histograms |

`parameters/<bt>/initial/latest/`: starting tables of the next run.
Cells as in HEmcCalPar: sector 0–5, position 0–162.

## Settings
`beamtimes/<bt>.conf`: hydra version, parameter file, event selection (`EVENT_BITS`, bit names of `hparticledef.h`),
target range, beam days, β periods, simulation. Defaults of all other settings (iterations, tolerances, job sizes) with
units in `common/settings.sh`; a conf can override them.
- `TIE_DATA_HISTS`, `TIE_SIM_HISTS`: the tie uses histograms of the analysis, filled with its own selection and
  simulation: TH3F `hEESame`, `hEEMix` (data) and `hEETrue` (simulated true pairs), axes E_min bin, E_max bin
  (photon-energy edges 100, 150, 200, 250, 300, 400, 500, 650, 850, 1300 MeV) and M_γγ. One pass per `tie` call;
  the analysis refills its data after `export`.
- `SIM_RPC_VETO_NS`, `SIM_RPC_VETO_CENTRE_NS`: simulated clusters with an RPC hit in this window are dropped (the data
  trees drop RPC-matched clusters); 0 switches it off.

Test on a few files: `BASE=<dir>`, `EXP_TREES=<list>`, `SIM_TREES=<list>`, `LEP_TREES=<list>`, `PARAMETERS=<dir>`
in the environment; `INITIAL_PARAMETERS=none` starts without the tables of `parameters/<bt>/initial/latest`.

The tree steps are skipped while their list in `lists/<bt>/trees/` exists.

## Method
- Photons: neutral clusters with E > 100 MeV inside the β window, pairs with opening angle > 8°, background from
  mixed events.
- Cell factors: c → c·m(π⁰)/m(cell) until the median change is below 0.2 %; cells without a stable fit get the
  median of their row or sector.
- Time dependence: π⁰ peak per sector in time bins, relative to the sector mean.
- Non-linearity: π⁰ peak in bins of the two photon energies compared with true pairs of the simulation, energy scale
  corrected until they agree within 0.3 %.
- Simulation: SMASH. mar19: trees of the Ag+Ag analysis; feb22: official p+p production; feb24: feb24 DSTs;
  apr25 uses the feb24 simulation.
