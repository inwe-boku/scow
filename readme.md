# Inferring the Local Social Cost of Wind Turbines

This project estimates the valuation of spatial attributes as implied by authorities' renewable-energy zoning decisions. Data processing uses the [cleo package](https://github.com/sebwehrle/cleo).

## Study Coverage

The repository now tracks three explicit case-study targets:

- `lower_austria_wind_2014`
- `lower_austria_pv_2022`
- `lower_austria_wind_2024`

Current implementation status:

- only `lower_austria_wind_2014` is implemented end-to-end in the numbered pipeline
- `lower_austria_wind_2024` now has an explicit live stage-1 payload and explicit stage-2 to stage-5 artifact namespaces, but it is still not marked executable because the 2024 covariate recipe and missing-input inventory are not yet closed out
- `lower_austria_pv_2022` has core public documents ingested, but no dedicated stage-1 data bundle or code path yet

Important clarification:

- the older runtime label `modern` is a legacy internal scenario label in parts of the current codebase
- it is not a canonical study id
- the legacy runtime modes `2014` and `modern` both remain supported for direct workflow comparisons
- explicit study ids keep a separate artifact namespace and do not accept conflicting runtime-scenario overrides
- the tracked high-level status file is [PROJECT_STATUS.md](/Users/nwesec/code/scow/PROJECT_STATUS.md)

## Data
The analysis includes proprietary data which must be obtained from:
- **Important Bird Areas**: BirdLife International via [BirdLife Data Zone](https://datazone.birdlife.org/site/requestgis)
- **Overnight Stays in Austrian Municipalities**: Statistics Austria (request via [info@statistik.gv.at](mailto:info@statistik.gv.at))

In this local checkout, historical 2014 copies of those restricted inputs are now staged under:

- `data/site/iba/`
- `data/site/tourism/`

The original 2014 wind-zoning geometry is also staged locally under `data/site/zones/`. Its canonical `Zonierung_noe.*` files now refer to the 2014 baseline layer, while the current public P20 layer remains alongside it as `RRU_WIND_ZONEN_P20_ROG14Polygon_0.*`.

Those local files are not tracked in git and are not redistributed by this repository. Fresh checkouts still need to obtain the restricted sources separately.

The sources of each study are named in `scow/studies.py` and described in `STUDIES.md`. Since 2026-12-13 stage 1 uses neither the Important Bird Areas nor the file of Statistics Austria: the bird zones proposed by BirdLife Austria and the overnight stays published by the state replace them. A missing source stops the run.

All other data are downloaded from sources referenced in:
```python
from scow.site_data import generate_data_dict
```

For the World Database on Protected Areas (WDPA), if the provided link is broken, find the latest link at [Protected Planet](https://www.protectedplanet.net/country/AUT).

## Installation
The code is developed in a Python 3.12 environment and relies heavily on the local `cleo` package, which currently requires Python 3.11 or newer. Other Python dependencies are listed in `environment.yml`. To create the canonical Python environment:
```bash
conda env create -n scow -f environment.yml
```
For `cleo` installation and usage, refer to the [cleo GitHub page](https://github.com/sebwehrle/cleo).

Apart from python, installations of GDAL and [R](https://www.r-project.org/) are required. Stage 4 uses [Gurobi](https://www.gurobi.com/) when `gurobipy` can be imported (the pixi environment installs it on macOS; a valid licence is then required) and HiGHS otherwise; for the integer program Gurobi is much faster and preferred.

Stage 2 now expects its R package set to be restored ahead of execution. The tracked lockfile is `renv.lock`. The canonical bootstrap path is:

```bash
Rscript --vanilla -e 'install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(lockfile="renv.lock")'
```

`discrete_choice.R` now bootstraps the project library from that lockfile at runtime, so later stage-2 runs and the focused stage-2 test use the tracked package set rather than whatever happens to be installed globally.

The repository also tracks the standard `renv` activation files:

- `.Rprofile`
- `renv/activate.R`

Those files support interactive and non-`--vanilla` R sessions. The canonical stage-2 pipeline still calls `Rscript --vanilla`, so the runtime guarantee for numbered-script execution remains the explicit bootstrap inside `discrete_choice.R`.

The current locked stage-2 package surface includes at least:
- `logitr`
- `tidyverse`
- `broom`
- `jsonlite`

To run the focused validation suite from the Python environment:

```bash
pytest
```

The suite includes guarded checks for the stage-2 R runtime, which skip rather than fail when R is not provisioned locally. The stage-4 solver tests run with whichever solver is installed.

## Execution
### Configuration
Configure the following settings in `config.py`:
```python
from pathlib import Path
import shutil

from scow.study import ScowStudy

repo = Path(__file__).resolve().parent
study = ScowStudy.from_study_id(
    "lower_austria_wind_2014",
    num_runs=500,              # repeated discrete-choice iterations
    selection_criterion="BIC", # "AIC" or "BIC"
    seed=42,                   # stage-2 replication seed
    min_distance_m=450.0,      # stage-4 minimum distance between turbines (centre to centre)
)

data_ver = study.scenario
artifact_key = study.artifact_key
num_runs = str(study.num_runs)
selection_criterion = study.selection_criterion
replication_seed = study.seed

rdir = Path(shutil.which("Rscript") or "Rscript")  # resolved from PATH at runtime
```

The selected `study` is now the authoritative home for the current project defaults and assumptions. The legacy module-level aliases such as `data_ver` and `num_runs` are still exported for compatibility with the current scripts.

Contract note:

- `study.scenario` controls runtime semantics such as turbine family and atlas loading
- `study.artifact_key` controls the artifact namespace written by stages 2 to 5
- in legacy scenario mode, `artifact_key == scenario`
- in explicit study mode, `artifact_key` is the study id while `scenario` remains the runtime label

For explicit study-level project planning rather than the legacy runtime scenario switch, use:

- `scow.study_registry.get_study(...)`
- `scow.pipeline.build_pipeline(...)`

Those helpers expose the three tracked study ids listed above and clarify which study is executable today.

Example:

```python
from scow.pipeline import build_pipeline

pipeline = build_pipeline("lower_austria_wind_2024")
print(pipeline.executable)      # False
print(pipeline.stages[0].status)  # "implemented"
```

To run the live 2024 stage-1 payload only:

```python
from scow.study import ScowStudy

study = ScowStudy.from_study_id("lower_austria_wind_2024")
```

`data/results` and `figures` are created automatically by the path helpers when downstream stages write outputs.

### Data Processing
Execute the scripts sequentially:

1. **01_spatial_data.py**: Retrieves and preprocesses wind resources data from the Global Wind Atlas and other spatial characteristics. The `lower_austria_wind_2014` runtime still writes `dc_data_2014.csv` and `dc_data_modern.csv` in `data/processed`. The explicit `lower_austria_wind_2024` stage-1 payload writes `dc_data_lower_austria_wind_2024.csv`.

2. **02_estimate_wtp.py**: A Python-first stage-2 driver around R code, producing files like `spatialdc_coefs_{datafile}_{run_name}.csv` in `data/results`.

   The method is selectable with `--method`: `paired_logit` (default, `paired_logit.R`) is fast and covers one zoned against one unzoned cell with fixed coefficients; `mnl_logitr` (`discrete_choice.R`) is general and slow. The method is recorded in `spatialdc_meta_{datafile}_{run_name}.json`, and results of one method are never replaced by the other.

   The primary configuration surface is now the Python `EstimationSpec` / preset API in `scow.estimation`. The script still runs directly with no arguments, and also supports a thin CLI for common overrides, for example:

   ```bash
   python 02_estimate_wtp.py --preset baseline --single --num-runs 50 --output-label check
   ```

   For explicit studies, conflicting `--scenario` overrides are rejected. For legacy scenario mode, `2014` and `modern` remain valid parallel runs.

   For noncanonical experimental runs from Python, use an explicit `output_label` so experimental artifacts do not overwrite the canonical baseline namespace.

   The legacy `pval` / significance-star outputs are retained for compatibility with the current tables and selection loop, but they summarize coefficient stability across repeated negative samples rather than classical single-fit logit inference.

3. **03_postprocess_wtp.py**: Computes the local social-cost artifact and writes `soco.nc` in `data/results`.

4. **04_optimal_siting.py**: Chooses the cheapest turbine cells for the whole study area that produce the annual generation target (`generation_target`, TWh) with a minimum distance between turbines (`min_distance_m`), also to the existing turbines known at the decision date (`distance_existing_turbines` from stage 1). One statewide integer program: the objective is energy times cost per MWh, the minimum distance is written as clique constraints. The linear relaxation (HiGHS) gives a lower bound and the energy price; a start solution comes from the integer problem over cells with unit cost up to price + 5 EUR/MWh. Unless it is already within the gap tolerance (0.1 %) of the lower bound, one integer problem over all cells that could still beat it follows, started from it; its bound is valid for the full problem, and the proven gap is written to `opt_meta_{artifact_key}_{objective}.json`. One time limit (6 h) covers all steps. The integer problems use Gurobi when `gurobipy` is installed and HiGHS otherwise. It writes final results to `opt_locations_{artifact_key}_{objective}.csv` and `opt_cost_{artifact_key}_{objective}.csv` in `data/results`.

   Stage 4 now also writes `opt_meta_{artifact_key}_{objective}.json` sidecars and uses shared validators for the final `opt_locations_*` / `opt_cost_*` / `opt_meta_*` bundle contract.

5. **05_postprocess_sites.py**: Unified reporting stage for both WTP/social-cost outputs and site-allocation outputs. It reads `soco_{artifact_key}.nc` plus the matching stage-4 outputs, then writes the WTP maps/distributions, turbine-allocation maps, social-cost curve, and LaTeX cost comparison table under the same artifact key. The 2014 baseline still keeps the canonical unsuffixed root outputs.

## Status Tracking

The repository now keeps the high-level study and implementation status in:

- [PROJECT_STATUS.md](/Users/nwesec/code/scow/PROJECT_STATUS.md)

The explicit study registry and pipeline-builder surface live in:

- [scow/study_registry.py](/Users/nwesec/code/scow/scow/study_registry.py)
- [scow/pipeline.py](/Users/nwesec/code/scow/scow/pipeline.py)

### Validation
The repository now includes a small focused validation suite covering:

- stage-2 reproducibility
- stage-2 artifact handoff on a tiny synthetic design matrix
- stage-3 social-cost dataset contract checks
- stage-4 final-output bundle validation and loading
- stage-4 minimum-distance constraints and a brute-force check of the solver
- stage-5 generation-target accounting
- stage-4 to stage-5 artifact handoff on synthetic outputs
- IGW scraper cache-contract validation
- on-demand output-path creation

### Logging
The numbered pipeline scripts now share a lightweight stderr logger with timestamped stage labels. This keeps the default workflow script-driven and console-oriented while making long stage runs and artifact writes easier to trace. The repository does not enable mandatory per-run log files by default.
