# π⁰ and η → γγ in Ag+Ag 1.23A and 1.58A GeV (HADES mar19, gen6), ECAL

π⁰ yields and flow (v1, v2) and η yields from ECAL diphotons, both beam energies.
The ECAL calibration tables are an input (`CORR` of the data-set conf).

## Usage
On vae25 (Debian 12, sbatch); the scripts source the cvmfs `defall.sh` themselves.
```bash
ssh vae25.hpc.gsi.de
./run_analysis.sh <ag158ag|ag123ag> <stage>     # DRY=1: print the commands only
```
Stages in order: `dst trees hists ana sets sys plots`, then `both` (plots of both energies).
Every step folder has a `run.sh <ds> ...` (usage without arguments), e.g.
```bash
bash 02_photon_trees/run.sh ag158ag exp test     # one job, 500 events
bash 03_pair_histograms/run.sh ag123ag set BETA_1
bash 04_pi0_yields/run.sh ag158ag REF
```
Batch steps (01–03) use the HADES `sendScript.sh` / `jobScript_SL.sh`; job lists `missing` (default), `all`, `test`.
Programs are rebuilt when missing or older than a source; ROOT macros use ACLiC.
`01_simulation_dst/hgeant` and `01_simulation_dst/gen23` run on Debian 10 (`SLURM_SINGULARITY_CONTAINER` set in their
`run.sh`); `gen23` builds with `apptainer`, which vae25 lacks: submit it from virgo.

## Steps
| dir | |
|---|---|
| `01_simulation_dst` | own SMASH sim DSTs with the data ECAL cluster settings → photon trees (hydra2-7.3); `hgeant/`: injected thermal η |
| `02_photon_trees` | DST → photon and lepton trees |
| `03_pair_histograms` | same/mixed pair histograms, embedding/sim photon-efficiency ratio |
| `04_pi0_yields` | π⁰ yields |
| `05_pi0_flow` | π⁰ flow, integrated flow |
| `06_eta` | η yield and flow |
| `07_systematics` | systematics |
| `08_plots` | plots of one data set and of both |

## Settings
- `datasets/<ds>.conf`: everything energy-specific (inputs, outputs, `PARAMS` overrides, `SETS_SKIP`).
- `parameters/REF.conf`: analysis defaults; `parameters/<GROUP>_<n>.conf`: systematic variations.
  Each set gets `$ANA/<SET>/parameters.conf`, read by `common/GlobalParameters.h`.
- `common/paths.sh`: `LUSTRE_USER` (owner of the lustre areas, default `$USER`), `RESULTS_BASE` (plots, default `~/scratch/pi0`).
- `common/env.sh`: hydra versions (`DEFALL`, `DEFALL_SIM`).

## Inputs
`inputs/trees` (start calibration, acceptance), `inputs/models` (transport-model flow), `inputs/ag158ag/chargedPions`
(π±, plots only), `inputs/world_data.txt`.
