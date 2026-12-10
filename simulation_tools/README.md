# simulation_tools

CORSIKA -> sim_telarray simulations of the PANOSETI array, using the [PANOSETI sim_telarray config](https://github.com/orelgueta/PANOSETI_sim_telarray_config). `run_simulation.py` runs a production as SLURM job arrays (one task per CORSIKA run), or one run at a time locally. Everything is set in one YAML config, see [`configs/simulation.example.yaml`](../configs/simulation.example.yaml).

* `run_simulation.py` - the pipeline
* `trace_photons.py` - traces CORSIKA's photons through the lens to the camera on their way to sim_telarray, see Optics
* `optical_model.py`, `resources/optical_model_data_pack.json` - the PANOSETI optical model it uses
* `notebooks/process_sims.ipynb` - processes a production into cleaned images and Hillas parameters, with diagnostics (the simulated `analysis_tools/process_pff.ipynb`)
* `notebooks/explore_sims.ipynb` - cuts, reconstruction and MC truth of a processed production (the simulated `analysis_tools/explore_events.ipynb`)
* `notebooks/gamma_hadron.ipynb` - a processed gamma production against a processed proton production: Hillas parameters, mean scaled width and length, and how well cuts and a BDT separate them
* `notebooks/proton_helium.ipynb` - a processed proton production against a processed helium production: Hillas parameters, reconstructed directions and shower cores
* `notebooks/data_mc.ipynb` - processed data against processed productions, with the same cuts
* [`configs/corsika.example.inp`](../configs/corsika.example.inp) - the CORSIKA input card every run's card is made from

## Requirements
* [CORSIKA 7](https://www.iap.kit.edu/corsika/index.php), verified for 78010, compiled with IACT, CHERENKOV, VOLUMEDET, VIEWCONE, SLANT, ATMEXT, QGSJET-III and UrQMD
* [sim_telarray](https://www.mpi-hd.mpg.de/hfm/~bernlohr/sim_telarray/), verified for release 2025.51.0
* [PANOSETI_sim_telarray_config](https://github.com/orelgueta/PANOSETI_sim_telarray_config), with `bypass_optics = 1` (see Optics)
* `zstd` on the `PATH`: CORSIKA and sim_telarray write their `.zst` files through it
* Python with `numpy`, `scipy`, `zstandard` and `pyyaml` (installing `heap` brings them); `gamma_hadron.ipynb` also needs `scikit-learn`

## Quick start
Copy the config and set the paths to your CORSIKA, sim_telarray and PANOSETI config installs:
```
cp configs/simulation.example.yaml my_simulation.yaml
```
Try one run locally first; for a quick test, set e.g. `corsika: {NSHOW: 2}` in the config (2 showers in the run; `--run 1` is the run number, not a shower count):
```
python simulation_tools/run_simulation.py run --config my_simulation.yaml --run 1
```
Add `--verbose` to also print CORSIKA's and sim_telarray's output (otherwise only in their logs in `<output_dir>/logs/`).
Then submit the production to SLURM. `--dry-run` writes the sbatch script without submitting it, so you can check it:
```
python simulation_tools/run_simulation.py submit --config my_simulation.yaml --dry-run
python simulation_tools/run_simulation.py submit --config my_simulation.yaml
```

## Stages
`run_simulation.py` has four commands, given as its first argument: `prepare`, `submit`, `run` and `simtel` (see Commands). `submit` sends a whole production to SLURM; `run` and `simtel` each do one task locally.

A stage is the part of the CORSIKA -> sim_telarray chain that `submit` sends to SLURM, chosen with `submit --stage`:

| stage | each array task runs | one array task per | same task run locally, one at a time |
|---|---|---|---|
| `full` (default) | CORSIKA, then sim_telarray | run number, `first_run` ... `first_run + n_runs - 1` | `run_simulation.py run --run N` |
| `simtel` | sim_telarray only, on a CORSIKA file that already exists | file matching `paths.corsika_input` | `run_simulation.py simtel --file PATH` |

Each SLURM array task itself calls `run_simulation.py run` or `run_simulation.py simtel`.

A CORSIKA run number only labels a run (and seeds it); it is not a number of showers. Each run simulates `NSHOW` showers (set in the template or the config's `corsika` section), so a production has `n_runs` runs and `n_runs x NSHOW` showers. Each shower is reused `CSCAT`'s first value times at random core positions, giving `n_runs x NSHOW x CSCAT` events. E.g. `first_run: 1`, `n_runs: 10`, `NSHOW: 10`, `CSCAT 5 ...` gives runs 1 ... 10, 100 showers and 500 events.

## Commands
Every command takes `--config` with the path to your simulation YAML, e.g.
```
python simulation_tools/run_simulation.py <command> --config my_simulation.yaml [flags]
```

### `prepare`
Checks the config's paths and writes every run's CORSIKA card to `<output_dir>/inputs/`. No other flags.

### `submit`
Writes a SLURM array script for a stage and submits it (the `full` stage runs `prepare` first).

| flag | |
|---|---|
| `--stage full` or `--stage simtel` | which stage to submit, see Stages (default `full`) |
| `--dry-run` | write the sbatch script but don't submit it |
| `--verbose` | passed on to the jobs, so their SLURM logs include CORSIKA's and sim_telarray's output |
| `--overwrite` | passed on to the jobs, so they redo outputs that already exist (each run's are replaced when it succeeds), e.g. to rerun the `simtel` stage under the same `tag` |

### `run`
The full stage for one CORSIKA run: CORSIKA, then sim_telarray. Give exactly one of `--run` or `--index`:

| flag | |
|---|---|
| `--run N` | CORSIKA run number `N`, e.g. `--run 1` |
| `--index I` | run number `first_run + I` (what the SLURM array tasks call) |
| `--overwrite` | redo outputs that already exist |
| `--verbose` | also print CORSIKA's and sim_telarray's output |

### `simtel`
sim_telarray only, on one existing CORSIKA IACT file. Outputs are named after the file, minus `.corsika.zst`. Give exactly one of `--file` or `--index`:

| flag | |
|---|---|
| `--file PATH` | the CORSIKA file, e.g. `--file sim_output/gamma_pointlike/corsika/gamma_pointlike_run000001.corsika.zst` |
| `--index I` | the I-th file (from 0) matching `paths.corsika_input`, sorted (what the SLURM array tasks call) |
| `--overwrite` | redo outputs that already exist |
| `--verbose` | also print sim_telarray's output |

`run` and `simtel` skip outputs that already exist, unless given `--overwrite`. They print timestamped progress: the run's card and work directory, a line per finished CORSIKA shower, how long each step took, sim_telarray's summary (triggered telescopes, events processed) and the output paths. `--verbose` also echoes the CORSIKA and sim_telarray commands and their full output, which otherwise only go to their logs (with `mode: pipe` sim_telarray's output only goes to its log either way).

## Data levels (mode)
The `full` stage produces two data levels: CORSIKA's air-shower output (Cherenkov photons at the telescopes) and sim_telarray's telescope events. `production.mode` sets which of them are kept:
* `files` - both. CORSIKA writes `<output_dir>/corsika/<name>_run<NNNNNN>.corsika.zst`, then sim_telarray runs on it. The kept CORSIKA files let you rerun sim_telarray later without rerunning CORSIKA.
* `pipe` - sim_telarray events only. CORSIKA streams its output straight into sim_telarray (`TELFIL |./simtel_pipe.sh`; the script holds the sim_telarray command, since CORSIKA doesn't allow shell syntax in `TELFIL`). This saves disk space, but any sim_telarray change means rerunning CORSIKA.

## Rerunning sim_telarray
The `simtel` stage reruns sim_telarray only, e.g. after a change to the PANOSETI config or to the `sim_telarray` section. Copy your config and give the copy a new `tag` in its `sim_telarray` section, so the new outputs go to `simtel/<tag>/` next to the earlier ones instead of being skipped as already done. The tag can be any name, e.g. one describing the change:
```yaml
sim_telarray:
  tag: threshold_5.5     # was v1
```
```
python simulation_tools/run_simulation.py submit --config my_simulation_v2.yaml --stage simtel
```
It runs on `paths.corsika_input`, a glob: by default this production's own CORSIKA files, but it can point at any CORSIKA IACT files.

## Config
Paths are resolved relative to the project root if not absolute; `~` and `$VARS` are expanded.

### paths
| key | |
|---|---|
| `corsika_run_dir` | CORSIKA's `run/` directory: the binary and the data tables it reads at runtime |
| `corsika_binary` | CORSIKA binary name, inside `corsika_run_dir` |
| `sim_telarray_dir` | sim_telarray install, the directory holding `bin/sim_telarray` |
| `sim_telarray_config` | the PANOSETI `.cfg`; its directory goes on sim_telarray's include path, so the `.dat` files next to it are found |
| `corsika_template` | CORSIKA card template, see below |
| `output_dir` | where everything is written, see Outputs |
| `corsika_input` | CORSIKA files for the `simtel` stage, as a glob (`null` = `<output_dir>/corsika/*.corsika.zst`) |
| `work_dir` | scratch space for each run while it runs (`null` = `$TMPDIR` if set, usually node-local on SLURM, otherwise `<output_dir>/work`). Each run's directory in it is deleted when the run succeeds, and the work directory too once it's empty (except `$TMPDIR`) |
| `processed_dir` | where `process_sims.ipynb` writes the processed production, as `<processed_dir>/<name>/<tag>/`. Keep it out of `output_dir`, which may be shared. No default: the notebooks raise while it's `null` or missing |

### production
| key | |
|---|---|
| `name` | prefix of every file name, `<name>_run<NNNNNN>` (letters, digits and `_.+-` only) |
| `mode` | which data levels are kept: `files` (CORSIKA and sim_telarray) or `pipe` (sim_telarray only), see Data levels |
| `first_run`, `n_runs` | number of runs, `n_runs`, and the CORSIKA run numbers they get, `first_run` ... `first_run + n_runs - 1` (at most 999999). Showers per run are `NSHOW` in the `corsika` section, see Stages. Many clusters cap SLURM job arrays at about 1000 tasks (`MaxArraySize`), so split bigger productions into several configs with different `first_run` |
| `seed` | base seed; each run's CORSIKA and sim_telarray seeds are derived from it and the run number, so a production can be regenerated exactly |

### corsika
keyword overrides applied to the template, e.g.
```yaml
corsika:
  NSHOW: 100
  ERANGE: [1E3, 1E5]
  PRMPAR: 14
  TELESCOPE:            # replaces every TELESCOPE line; rows are x y z r in cm
    - [0., 0., 0., 25]
    - [100.E2, 0., 0., 25]
```
Lists are joined with spaces; keywords missing from the template are added before `EXIT`. `RUNNR`, `SEED`, `TELFIL` and `DIRECT` are set by the pipeline and can't be overridden.

### sim_telarray
| key | |
|---|---|
| `telescope_theta`, `telescope_phi` | telescope pointing [deg], in sim_telarray's convention (zenith angle; azimuth from north, clockwise). `null` = `wobble_offset` from the CORSIKA primaries' direction (the `VIEWCONE` axis): zenith = middle of `THETAP`, azimuth = 180 + `ARRANG` − middle of `PHIP`, read from each CORSIKA file's header (from the card in pipe mode). An explicit value overrides it, with a warning if the pointing is then not `wobble_offset` from that direction. It goes to `trace_photons.py` and `<name>.pointing.json`, not to sim_telarray, whose log says the zenith (see Optics) |
| `wobble_offset`, `wobble_direction` | point the telescopes `wobble_offset` [deg] from the primaries' direction, towards `wobble_direction` [deg] from north, clockwise (0 = N, 90 = E, 180 = S, 270 = W). The wobble moves the telescopes, so a N wobble puts the source south of the camera center. North and east are the ground's, carried from the zenith to the primaries' direction along the great circle between them: exact at the zenith, and on the meridian N/S are towards the zenith or horizon. `0.0` = on the primaries' direction |
| `tag` | output subdirectory under `simtel/` and `logs/` |
| `defines` | preprocessor macros (`-D`), e.g. `PANOSETI_TRIGGER_PIXELS: 1` |
| `parameters` | config parameter overrides (`-C`), e.g. `discriminator_threshold: 5.5`; lists are joined with commas. The default config sets `pedestal_events: 10`, the pedestal frames per run that `heap.process_simulation` needs (see Reading the outputs). Not `bypass_optics`, which belongs in the PANOSETI config |
| `optics` | the lens, traced by `trace_photons.py` (see Optics): `thick_lens` (`true`: the lens's grooves traced one by one; `false`: thin lens with the ideal aspheric profile) and `focal_offset` [cm] (camera plane at the focal length, 60.78 cm at 546 nm, + `focal_offset`; the focus scan's best focus, the default since 2026-11-09, is `-0.6`, 6 mm closer to the lens) |

### pipeline
Image processing of the production in `process_sims.ipynb`, with the same keys as an analysis config's `pipeline` section (see `configs/analysis/crab.yaml`), so the simulations can be cleaned the same way as the data they're compared to; `data_mc.ipynb` warns when they weren't. No default: `process_sims.ipynb` raises while it's missing.

| key | |
|---|---|
| `image_threshold`, `border_threshold` | `heap.image_cleaning.threshold_clean()`'s per-pixel cuts, in units of pedvar |
| `keep_brightest_island` | keep only each image's brightest island of surviving pixels |

### slurm
| key | |
|---|---|
| `partition`, `account` | `#SBATCH --partition` / `--account` (`null` = left out) |
| `time`, `mem` | per array task, e.g. `"04:00:00"` and `4G` |
| `max_concurrent` | maximum array tasks running at once (`null` = no limit) |
| `mail_user`, `mail_type` | email for SLURM notifications (`null` = none) and the events to send, e.g. `END,FAIL` (once for the whole array) or `END,FAIL,ARRAY_TASKS` (once per task) |
| `python` | the Python that runs `run_simulation.py` on the nodes (`null` = the one running `submit`) |
| `extra_options` | more `#SBATCH` options, e.g. `["--qos=normal"]` |
| `setup` | shell lines run before the pipeline in each job, e.g. `module load ...` or activating a conda environment |

## CORSIKA template
[`configs/corsika.example.inp`](../configs/corsika.example.inp) is a complete CORSIKA card: the 7-telescope layout at `OBSLEV 1700.E2`, every telescope at `z = 0` (see Telescope heights), 10 gammas per run (`NSHOW 10`) from a 3-100 TeV power law with index -2.7 (`ERANGE 3E3 1E5`, `ESLOPE -2.7`), each used 20 times (`CSCAT 20 800.E2 0.`), one photon per bunch (`CERSIZ 1.`, see Optics), and primary directions from a viewing cone around 20 deg zenith angle (`THETAP 20. 20.`, `PHIP 0. 0.`, `VIEWCONE 0. 0.`). Each production in `configs/simulation/` has its own card (`<name>.inp`) holding every setting it runs with, so its config's `corsika` section is empty; use that section for a quick change, e.g. `NSHOW: 2` for a test. For each run the pipeline sets `RUNNR`, the `SEED` lines (as many as the template has) and `TELFIL`; `<output_dir>/inputs/` holds each run's final card.

### Array layout
![PANOSETI array layout](array_layout.png)

The template's `TELESCOPE` lines (`x y z r` in cm, `z` above `OBSLEV`: see Telescope heights below) place the 7 telescopes in CORSIKA's array frame, x north and y west, with `ARRANG` the angle from magnetic north to that x axis. The plot shows them on the ground, east right and north up; labels are each telescope's (x, y) in m. The shaded circle is where `CSCAT 20 800.E2 0.` throws shower cores: uniformly within 800 m of the array origin (+), at least 428 m beyond every telescope (a `0.` second value makes the area a circle of the first value's radius). `python simulation_tools/plot_array_layout.py` redraws the plot from the template.

`VIEWCONE inner outer` draws each primary's direction uniformly in solid angle between `inner` and `outer` degrees of the cone's axis (`THETAP`/`PHIP`, which must then have equal low and high values). The telescopes point along the axis, offset by `sim_telarray.wobble_offset`, when `sim_telarray.telescope_theta`/`telescope_phi` are `null`, so without a wobble the cone angles are off-axis angles. The cards use:

| sample | `VIEWCONE` |
|---|---|
| point-source gammas, on-axis or at a wobble offset (`sim_telarray.wobble_offset`/`wobble_direction`): the template, `gamma_pointlike.inp` | `VIEWCONE 0. 0.` |
| diffuse protons and helium: `proton_diffuse.inp`, `helium_diffuse.inp` | `VIEWCONE 0. 15.` |

The 15 deg diffuse cone covers the ~10 deg field of view (corners ~7 deg off-axis) and the showers from outside it whose images still reach the camera: distant showers are seen up to ~11 deg off axis (parallax), and 8 deg would cut into the triggered tail.

Keep `OBSLEV` matched to sim_telarray's `altitude` and its atmospheric transmission table: sim_telarray refuses a table more than 25 m from its altitude, or gives zero transmission below the table's lowest altitude. sim_telarray ships no table for 1700 m, so the PANOSETI config sets `altitude = 1700` with `atm_trans_1680_1_10_0_0_1680.dat` (the same settings as the 1650 m one).

### Telescope heights
> [!WARNING]
> Put `OBSLEV` at the array's height and every telescope at `z = 0` (CORSIKA raises each to `z = r`), not at its true height. CORSIKA's IACT grid pre-check picks the telescopes a photon bunch can hit from where the bunch crosses the observation level, so a telescope far above `OBSLEV` misses the bunches that travel at large angles to the shower direction: with the telescopes 35-49 m above `OBSLEV`, photons more than ~2.5 deg from the shower direction never reach them, so image light more than ~2.5 deg from where the shower direction falls in the camera (the far ends of long images from distant cores) is lost. The telescopes' height differences, up to 14.5 m, are lost with `z = 0`. The template and every production card here do this, at `OBSLEV 1700.E2`, with each telescope's true height in its comment.

## Optics
sim_telarray doesn't simulate the lens well enough. CORSIKA's output always goes through `trace_photons.py` on its way to sim_telarray (`trace_photons.py <corsika file> - | sim_telarray ... -`, or after CORSIKA in the same pipe with `mode: pipe`), which traces every photon bunch through the PANOSETI optical model (`optical_model.py`) to the camera:
* each bunch gets a wavelength, drawn from the Cherenkov spectrum (1/λ²) over CORSIKA's wavelength range (`CWAVLG`), as sim_telarray would otherwise draw it, so the refraction (PMMA's n(λ): the chromatic PSF), the lens's transmission, and sim_telarray's PDE and atmosphere all use the same one
* its photons are scaled by the lens's (PMMA) transmission at that wavelength, or set to 0 if the lens vignettes it. Every card has one photon per bunch (`CERSIZ 1.`): a bunch lands on one camera point at one wavelength, so bigger bunches would make the pixel signals more variable than Poisson (about 2x with `CERSIZ 5.`)
* its position becomes where it lands on the camera; direction, time and emission height are kept (sim_telarray's airmass uses the direction)

sim_telarray then takes the positions as camera positions and skips its own optics (`bypass_optics = 1` in the PANOSETI config; the pipeline checks for `Bypassing optics` in its log). It also points at the zenith whatever it's given, so its events' header and log say zenith: the real pointing is in `<name>.pointing.json`, which `heap.read_simtel.read_run_header()` reads. Camera coordinates are sim_telarray's: +x towards higher altitude, +y towards lower azimuth.

`sim_telarray.optics` picks the thin or thick lens model and the camera's distance from the lens.

## Outputs
```
<output_dir>/inputs/<name>_run<NNNNNN>.inp                 CORSIKA cards
<output_dir>/corsika/<name>_run<NNNNNN>.corsika.zst        CORSIKA IACT files (`mode: files` only)
<output_dir>/simtel/<tag>/<name>_run<NNNNNN>.simtel.zst    sim_telarray events
<output_dir>/simtel/<tag>/<name>_run<NNNNNN>.hdata.zst     sim_telarray histograms
<output_dir>/simtel/<tag>/<name>_run<NNNNNN>.pointing.json the real pointing and the optics settings (see Optics)
<output_dir>/logs/<name>_run<NNNNNN>.corsika.log
<output_dir>/logs/<tag>/<name>_run<NNNNNN>.simtel.log
<output_dir>/logs/<tag>/<name>_run<NNNNNN>.trace.log       trace_photons.py: bunches, vignetted, photons through the lens
<output_dir>/slurm/<job>.sbatch                            submitted script
<output_dir>/slurm/<job>.yaml                              config copy that submission's jobs read
<output_dir>/slurm/<job>.files                             simtel stage: its input files, one per array task
<output_dir>/slurm/logs/<job>_<SLURM job id>_<task>.out    job stdout/stderr
```
with `<job>` = `<stage>_<tag>_<YYYYmmdd-HHMMSS>`. Because each submission's jobs read their own config copy, editing the config or submitting again doesn't change jobs already queued.

## Reading the outputs
`heap.process_simulation.process_simulation()` runs a production through the same image processing as the pff data (`heap.process_dataset.process_image()`) and writes the same outputs, per telescope:
```python
import glob
from heap.process_simulation import process_simulation

files = sorted(glob.glob("sim_output/gamma_pointlike/simtel/v1/*.simtel.zst"))
results, showers = process_simulation(files, "/path/to/processed/gamma_pointlike/v1", "gamma_pointlike")
```
```
<out_dir>/T<telescope id>/<name>/<name>.npz           cleaned_images and Hillas parameters, as process_dataset() writes them
<out_dir>/T<telescope id>/<name>/calibrations.npz     pedestals, pedestal_variances and gain, as build_calibrations() writes them
<out_dir>/<name>_showers.npz                          MC truth per event
<out_dir>/<name>_processing.json                      the settings it was processed with
```
* Rerunning on an `out_dir` that already has the production reuses it if the settings match `<name>_processing.json`, and raises if they don't (or it's missing), unless `reprocess=True`, as `heap.events.process_night()` does for the data.
* Pedestals and pedvars are calculated with `heap.make_pedestals.calculate_pedestal_and_pedvar()`, as for the data, but from sim_telarray's pedestal frames (NSB and noise only), pooled over all the runs. Their number per run is `pedestal_events` in the config's `sim_telarray: parameters` (10 by default); each telescope needs at least 100 in total, so 10+ runs. Each pedestal event adds about 0.2 s of sim_telarray time and 5 KB (all 7 telescopes) to a run.
* The gain is flat (1): every simulated pixel has the same nominal gain.
* The data-only steps (packet loss and rate spike cuts, meridian flips, mount logs) are left out.
* Telescopes are sim_telarray's ids, 1 ... n in the order of the CORSIKA `TELESCOPE` lines.
* The Hillas parameters have `Run` and `EventID` in place of the data's `Timestamp`: images of the same event share them, and they are the key into the showers (energy, direction, core, Xmax, ...). Match on them, not on timestamps: a simulated event's times are when sim_telarray processed it.

### Notebooks
Both notebooks read the production from a simulation config (`CONFIG`, by default `configs/local.yaml`'s `gamma`, see [This machine's paths](../README.md#this-machines-paths): a production's config, or the copy it was submitted with, `<output_dir>/slurm/<job>.yaml`) and run from `simulation_tools/`. Run `process_sims.ipynb` first: it writes `<processed_dir>/<name>/<tag>/` (reused if it's already there with the same settings, see above), which `explore_sims.ipynb` reads. The functions they call are in `heap.process_simulation`:
* `load_events()` reads the processed outputs back as array events, matched by `Run` and `EventID`, in the layout of `heap.events.build_array_events()`, so `heap.events.apply_cuts()` and `heap.reconstruction` work on them unchanged. Each image gets `impact`, its telescope's distance from the shower axis, and each shower `true_x`, `true_y`, the primary's direction in the camera relative to its run's pointing.
* Camera coordinates are sim_telarray's, fixed to the alt-az mount: +x towards higher altitude, +y towards lower azimuth (`camera_position()`). This is measured from the images, which are displaced towards the shower core, not taken from sim_telarray's documentation.
* `plot_energies()` plots the effective area in each energy bin as
  ```
  A_eff = A_sim x N_selected / N_simulated
  ```
  * `A_sim` = pi x `core_range[1]`^2, the circle on the ground that the shower cores were scattered over.
  * `N_selected` = the events in the bin that triggered (or passed the cuts).
  * `N_simulated` = all events simulated in the bin, triggered or not. The `.simtel.zst` files only hold triggered events, so it's counted from sim_telarray's histogram of every simulated event in the `.hdata.zst` files (`simulated_counts()`), summed over every run. Its energy bins are 0.05 in log10, so `energy_bins` must lie on those edges.

`gamma_hadron.ipynb`, `proton_helium.ipynb` and `data_mc.ipynb` compare samples: two productions (`GAMMA_CONFIG`, `PROTON_CONFIG`, or `PROTON_CONFIG`, `HELIUM_CONFIG`), or the data's analysis config (`CONFIG`, as in `analysis_tools/explore_events.ipynb`) and one simulation config per production (`SIM_CONFIGS`). The productions default to `configs/local.yaml`'s `gamma`, `proton`, and `helium`. Each production is read with `heap.process_simulation.load_production()`; the plotting, the mean scaled width and length and the cut efficiencies are functions in the notebooks themselves.
* Each shower is weighted from the production's simulated power law to `SPECTRAL_INDEX` (None = as simulated). Every histogram, profile and efficiency of a production is weighted.
* Only parameters that don't depend on the camera's orientation are compared, since the data's cameras are fixed to the sky and the simulation's to the alt-az mount.
* The lookup tables hold the gammas' median and sigma (84% - 16% range) of width and length per bin of size and reconstructed impact (`impact_reco`), interpolated between bins; an event's mean scaled width (`MSCW`) is the mean over its images of (width - median) / sigma, weighted by (median / sigma)^2, the same for length (`MSCL`).
* The cut scans give the fraction of each sample a cut keeps and the quality factor Q = (gammas kept) / sqrt(protons kept), among the events with a value of the cut's column.
* `data_mc.ipynb` stands a simulated telescope in for each data telescope (`SIM_TELESCOPES`, by the order of the `TELESCOPE` lines) and checks that every sample was cleaned with the same settings.

### Readers
`heap.read_simtel` is the reader underneath: `read_events()` returns the same (N, 32, 32) arrays as the pff and root readers, indexed [row, col] with columns along the camera's x, with sim_telarray's artificial `fadc_pedestal` offset removed and NSB and noise left in. Each telescope's pedestal frames are kept separate from its shower images (`pedestal_frames`), and `read_events(files, true_images=True)` also gives each image's true photoelectrons per pixel.
* `read_simulated_showers()` gives every simulated event, triggered or not, by core distance and energy, from the `.hdata.zst` histogram files; `heap.process_simulation.plot_core_fractions()` uses it to check that the core radius is large enough. The distance is in the plane perpendicular to the shower.
* `read_run_header()` gives the pointing, telescope positions and what was simulated (`n_showers x n_use` events, energy range, spectral index, core range, viewcone), e.g. for effective areas. The pointing comes from `<name>.pointing.json` next to the file, else from the file's header; a file pointing at the zenith without one raises.

## Failures and reruns
Each run works in its own scratch directory and moves its outputs to `output_dir` only when CORSIKA reports `END OF RUN`, `trace_photons.py` and sim_telarray report they finished, and sim_telarray skipped its optics. A failed run raises an error naming its log and keeps its scratch directory for debugging. Runs whose outputs exist are skipped, so submitting the same config again reruns only the failed ones.
