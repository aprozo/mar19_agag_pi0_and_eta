# π⁰ and η → γγ in Ag+Ag 1.23A and 1.58A GeV (HADES mar19, gen6) with the ECAL

Neutral pion yields and flow (v1, v2) and η yields from ECAL diphotons, one code base for both beam energies.
Rapidity y_cm = y_lab − MIDRAPIDITY (0.822 at 1.58, 0.741 at 1.23). The ECAL calibration is an input (tables on lustre).

## Data sets
`datasets/ag158ag.conf`, `datasets/ag123ag.conf`: everything energy-specific (DST and tree locations, days, sector list,
centrality file, mid-rapidity, simulation samples, parameter overrides, sets not produced or not in the systematics, calibration
and output directories). Lines marked `new` are the values for the planned lustre layout.

## Layout
| dir | what |
|---|---|
| `run_analysis.sh` | the chain: `./run_analysis.sh <ag158ag\|ag123ag> <stage>` (`DRY=1` prints the commands); calls the step `run.sh` files |
| `common/` | shared headers, `GlobalParameters.h` (analysis keys), `paths.sh` (data-set conf), `env.sh` (`X`: container), `chain.sh` (shell helpers) |
| `datasets/` | one conf per data set |
| `parameters/` | `REF.conf` (both data sets) + variation sets `GROUP_n.conf` (one change each) |
| `inputs/` | `trees/` (start calibration and sim acceptance of the tree step), `ag158ag/chargedPions` (cross-check), `models/` (transport-model flow, `make/`: production), `world_data.txt` |
| `01_simulation_dst/` | own SMASH sim DSTs with the data ECAL cluster settings → photon trees (`simDstToTree.sh`); `hgeant/`: injected thermal η |
| `02_photon_trees/` | DST → photon tree (per-cell ToT) + lepton tree |
| `03_pair_histograms/` | photon selection, same/mixed pairs; embedding efficiency ratio (`effRatio.C`) |
| `04_pi0_yields/` | `yields.C` |
| `05_pi0_flow/` | `flow.C`; integrated flow and its systematics (`flowInt.C`, `flowDerive.C`, `flowSys.C`) |
| `06_eta/` | `eta.C`, `etaFlow.C`; `etaInjected.C` (η with the injected sample, 1.23) |
| `07_systematics/` | `systematics.C` (π⁰), `etasys.C` (η), `binSys.C` (per-bin yield systematics) |
| `08_plots/` | `plots.C`, `etaPlots.C`, `worldPlots.C`; both energies: `pi0Both.C`, `worldBoth.C`, `flowBoth.C`, `flowModels.C`, `massGrid.C` |

Every step folder has a `run.sh <ds> …` (usage when called without arguments) that does the step for a data set and also
works by hand for one piece (e.g. `bash 04_pi0_yields/run.sh ag158ag BETA_1`). Batch steps (01, 01/hgeant, 02, 03): `run.sh`
builds the job list (`missing|all|test`), builds the program in the container when its sources are newer (HADES reference
Makefile, installed in the step folder), stages the inputs on lustre under `$SUBBASE`, calls the plain HADES `sendScript.sh`
(job array, rsync of the step folder, `sbatch --array`), waits for the jobs and merges their outputs; `jobScript_SL.sh` runs
one executable per job.

## Run (virgo host shell; sbatch does not work inside the container)
```bash
ssh virgo; cd pi0_ecal_mar19
./run_analysis.sh                                     # usage and stages
DRY=1 ./run_analysis.sh ag123ag ana                   # print the commands of a stage
cp run_analysis.sh x.sh; nohup bash x.sh ag158ag sys > sys.log 2>&1 &
```
Stages in production order: `dst trees hists ana sets sys plots`, then `both` (both energies). The injected η (1.23,
`ETA_INJECTED=1`) runs inside `dst`, `hists` and `sys`.

Single steps:
```bash
bash 02_photon_trees/run.sh ag158ag exp test                                    # one job: one file, 500 events
INPUTS=<HGeant input list> bash 01_simulation_dst/run.sh ag123ag <name> test    # one sim DST + tree job, 500 events
bash 03_pair_histograms/run.sh ag123ag set BETA_1                               # all histograms of a set
bash 04_pi0_yields/run.sh ag158ag REF                                           # yields of REF
```
Outputs: `$ANA/<SET>/` (histograms, yields, flow, η; `systematics.root`), plots in `$RESULTS` (data-set conf),
both energies in `~/scratch/pi0/results/both`.

## Simulation DSTs (`01_simulation_dst/`)
hydra2-7.3 (7.6 crashes in ~14 % of the inputs: RICH hits with an invalid sector in `HParticleEvtInfoFiller`).
Data ECAL cluster settings (±2 ns, 10 MeV cell cut, RPC match 2 ns). One input line = one merged HGeant input
(`smash,delta`; the reference simulation is SMASH at both energies); `NPER` inputs per job. Options (environment): `INPUTS`,
`NPER`, `KEEP_DST`, `TREEDIR`; outputs `$OWN/<name>/{root,trees}`; crashed DSTs are dropped.
