## Requirements

The workflow uses R and Google Earth Engine. Microclimate modelling and
subsequent processing were run on a high-performance computing (HPC)
cluster using the SLURM scheduler.

The full workflow is computationally intensive and was designed for HPC
execution. SLURM submission scripts are provided in `scripts/HPC/`.
Before use, adapt file paths, account names, partitions and resource
requests to your computing environment.

## Workflow

Run R scripts from the repository root so that relative paths resolve
correctly. First, edit `scripts/parameters.R` to specify file paths and
site settings.

All scripts rely on functions located in the `scripts/helpers/` folder. 
All functions are loaded into the project by the `scripts/parameters.R` script.

### 1. Process LiDAR data.

Run the following R scripts in order:

- `scripts/ProcessLiDAR.R`
- `scripts/ForestClasses.R`
- `scripts/StrataBoundaries.R`

### 2. Prepare microclimate model inputs.

Download land-cover and PAI data from Google Earth Engine, eg:

- `scripts/gee/DownloadSentinel.js`
- `scripts/gee/DownloadMODIS.js`

Run the site-specific land-cover processing script, eg: 

- `scripts/land_cover/process_landcover_Imbalanga.R`

followed by:

- `scripts/CalcPAI.R`
- `scripts/GroundMetrics.R`
- `scripts/processMacroclimate.R`

### 3. Run the microclimate model and process outputs.

Submit the shell scripts from a terminal on the HPC cluster using
`sbatch`. For example:

```bash
sbatch scripts/HPC/batch-imbalanga.sh
```

The submission stages are listed below. Allow each stage to complete
before submitting any stage that requires its outputs.

1. `01-batch-imbalanga.sh` and `01-micro.R`— run the model for Imbalanga; use the
   corresponding submission scripts for other sites.
2. `02-batch-output.sh` and `02-model-outputs.R`— process raw model tiles into merged daily summaries.
3. `03-batch-dailymax.sh` and `03-MeanDailyMax.R`- derive daily maximum temperatures
4. `04-batch-SDvertical.sh` and `04-ColSDVertical.R`- calculate the daily SD of max temperatures for each vertical forest column for each year.
5. `05-batch-SDtime.sh` and `05-ColSDTime.R` - calculate the SD of daily max temperatures for each voxel over time.
6. `06-batch-SDverticalZones.sh` and `06-ColSDVerticalStrata.R` - calculate the above metrics for each strata layer
7. `07-batch-yearVars.sh` and `07-yearlyVariables.R` - derive yearly temperature variables for climate distinctness

All submission scripts are located in `scripts/HPC/`.


### 4. Analyse results.

- `scripts/strata_means.R`
- `scripts/scale_variables.R`
- `scripts/tmax_warming.R`

### 5. Models.

- `scripts/models_PAI.R`
- `scripts/modelsCD.R`
- `scripts/models_PAI.R`
- `scripts/modelsCD.R`


### 6. Generate main Figures.

- `scripts/Fig1.R`
- `scripts/Fig3.R`
- `scripts/Fig4.R`
- `scripts/Fig5.R`

### 7. Generate supplementary tables and figures.

Run the statistical analysis and figure-generation scripts using the
outputs produced above.