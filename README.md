# π⁰ and η → γγ in Ag+Ag 1.23A and 1.58A GeV (HADES mar19, gen6) with the ECAL

Neutral pion yields and flow (v1, v2) and η yields from ECAL diphotons, one code base for both beam energies.
Rapidity y_cm = y_lab − MIDRAPIDITY (0.822 at 1.58, 0.741 at 1.23). The ECAL calibration is an input (tables on lustre).

## Data sets and parameters
`datasets/ag158ag.conf`, `datasets/ag123ag.conf`: everything energy-specific (DST and tree locations, days, embedding day
`EMB_DAY`, sector list, centrality file, mid-rapidity, Glauber participants, simulation productions and samples, parameter
overrides `PARAMS`, sets not produced, calibration and output directories), every key with a short comment.
`parameters/REF.conf`: the default of every analysis key with unit and meaning; a set `parameters/<GROUP>_<n>.conf` changes
one thing (`PARAMS_<SET>` of a conf replaces it for that data set). The chain writes `$ANA/<SET>/parameters.conf` =
REF.conf + PARAMS + paths + set lines; `common/GlobalParameters.h` reads it and warns about keys missing in older files.

Locations (`common/paths.sh`): `LUSTRE_USER` (default `prozorov`) owns the lustre areas of the confs (inputs and outputs).
Another user keeps the default to read the existing inputs; `LUSTRE_USER=<user>` sends everything (outputs, job
snapshots `SUBMISSION_BASE`) to the area of that user, which then needs the inputs. `RESULTS_BASE` (default
`~/scratch/pi0`): plots and tables, `RESULTS` of a conf below it. `UNIGEN`: UniGen classes, only for `inputs/models/make`.

## Layout
| dir | what |
|---|---|
| `run_analysis.sh` | the chain: `./run_analysis.sh <ag158ag\|ag123ag> <stage>` (`DRY=1` prints the commands); calls the step `run.sh` files |
| `common/` | shared headers, `GlobalParameters.h` (analysis keys), `paths.sh` (locations), `env.sh` (`X`: container), `chain.sh` (shell helpers) |
| `datasets/` | one conf per data set |
| `parameters/` | `REF.conf` (defaults, both data sets) + variation sets `GROUP_n.conf` (one change each) |
| `inputs/` | `trees/` (start calibration and sim acceptance of the tree step), `ag158ag/chargedPions` (π± for comparison plots only), `models/` (transport-model flow, both energies; `make/`: production), `world_data.txt` |
| `01_simulation_dst/` | own SMASH sim DSTs with the data ECAL cluster settings → photon trees (`simDstToTree.sh`); `hgeant/`: injected thermal η |
| `02_photon_trees/` | DST → photon tree (per-cell ToT) + lepton tree |
| `03_pair_histograms/` | photon selection, same/mixed pairs; embedding efficiency ratio (`effRatio.C`) |
| `04_pi0_yields/` | `yields.C` |
| `05_pi0_flow/` | `flow.C`; integrated flow and its systematics (`flowInt.C`, `flowDerive.C`, `flowSys.C`) |
| `06_eta/` | `eta.C`, `etaFlow.C`; `etaInjected.C` (η with the injected sample, 1.23) |
| `07_systematics/` | `systematics.C` (π⁰), `etasys.C` (η), `binSys.C` (per-bin yield systematics) |
| `08_plots/` | `plots.C`, `etaPlots.C`, `worldPlots.C`; both energies: `pi0Both.C`, `worldBoth.C`, `flowBoth.C`, `flowModels.C`, `massGrid.C` |

Every step folder has a `run.sh <ds> …` (usage when called without arguments) that does the step for a data set and also
works by hand for one piece (e.g. `bash 04_pi0_yields/run.sh ag158ag BETA_1`). A failing step (macro exit code or compile
error, missing output, failed build or batch production) stops the step and the chain. Batch steps (01, 01/hgeant, 02, 03):
`run.sh` builds the job list (`missing` (default) `|all|test`), builds the program in the container when its sources are
newer (HADES reference Makefile, installed in the step folder), stages the inputs on lustre under `$SUBMISSION_BASE`, calls
the plain HADES `sendScript.sh` (job array, rsync of the step folder, `sbatch --array`), waits for the jobs and merges their
outputs; `jobScript_SL.sh` runs one executable per job.

## Run (virgo host shell; sbatch does not work inside the container)
```bash
ssh virgo; cd pi0_ecal_mar19
./run_analysis.sh                                     # usage and stages
DRY=1 ./run_analysis.sh ag123ag ana                   # print the commands of a stage
nohup ./run_analysis.sh ag158ag sys > sys.log 2>&1 &  # long stage; the script may be edited meanwhile (stages are one function)
```
Stages in production order: `dst trees hists ana sets sys plots`, then `both` (both energies). The injected η (1.23,
`ETA_INJECTED=1`) runs inside `dst`, `hists` and `sys`.

Single steps:
```bash
bash 02_photon_trees/run.sh ag158ag exp test                                    # one job: one file, 500 events
INPUTS=<HGeant input list> bash 01_simulation_dst/run.sh ag123ag <name> test    # one sim DST + tree job, 500 events
bash 01_simulation_dst/hgeant/run.sh ag123ag 1 1 test                           # one injected-eta HGeant job, 100 events
bash 03_pair_histograms/run.sh ag123ag set BETA_1                               # all histograms of a set
bash 04_pi0_yields/run.sh ag158ag REF                                           # yields of REF
```
Environment of the batch steps: `JOBPREFIX` (prefix of the job names, e.g. to run two productions side by side),
`SUBMISSION_BASE` (other submission area), `OUTDIR` (02, hgeant: other output dir), `RESOURCES` (03: sbatch resources),
`NICE` (hgeant: `sbatch --nice`); 01 also `INPUTS`, `NPER`, `NEVENTS`, `NJOBS`, `KEEP_DST`, `TREEDIR` (below).

Outputs: `$ANA/<SET>/` (pair histograms `exp.root`, `emb.root`, `sim.root` = sum of `sim_<sample>.root`, `sim_effref.root`,
`photonEffRatio.root`; `yields.root`, `flow_exp.root`, `eta.root`), `$ANA/systematics.{root,log}`,
`$ANA/eta_systematics.{root,log}`, `$ANA/flowint/` (integrated flow, `flowsys.txt`), per-bin yield systematics
`$RESULTS/binsys/differential_systematics_smoothed.txt` with plots (log `$ANA/binsys.log`); plots in `$RESULTS`,
both energies in `$RESULTS_BASE/results/both`.

## Simulation DSTs (`01_simulation_dst/`)
hydra2-7.3 (7.6 crashes in ~14 % of the inputs: RICH hits with an invalid sector in `HParticleEvtInfoFiller`); the tree
program is built for it separately (`02_photon_trees/exp_sim_to_photons_hydra73`, build dir `build_hydra73`).
Data ECAL cluster settings (±2 ns, 10 MeV cell cut, RPC match 2 ns); DST parameters `SIM_PARAM_FILE`, field `SIM_REFID`.
Productions `SIM_PRODUCTIONS` (`<name>:<HGeant input list>:<inputs per job>`); one input line = one merged HGeant input
(`smash,delta`; the reference simulation is SMASH at both energies). Options (environment): `INPUTS` (input list; default
the first `NJOBS` (200) lines of the official job array), `NPER` (inputs per job), `NEVENTS` (events per input, default
100000), `KEEP_DST` (1: keep the DSTs in `$SIM_OWN_DIR/<name>/root`), `TREEDIR` (other tree dir). Trees
`<name>_<n>.root` in `SIM_TREE_OUTPUT_DIR` of the conf, else `$SIM_OWN_DIR/<name>/trees`; crashed DSTs are dropped.
