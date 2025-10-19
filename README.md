# cl_school_nga_spde
This repository contains code for a project aiming to jointly model the spatial risk of child labour and out-of-school children in Nigeria, using data from UNICEF MICS.

## Contents

This repository contains the following code files:
- `get_school_location.R` which obtains school location data from https://maps.giga.global API
- `spatial_covariates.R` which preprocesses all covariates for use in modelling
- `models.R` which runs three models: one with only spatial effects, one with fixed-effect covariates, and one with spatially varying coefficients
- `vis_model_results.R` which produces plots and tables describing model results

In addition, the following data are contained in the `/data` folder:
- `/glad_lulc2019` contains land cover data for Nigeria in 2019 from GLAD:
- `/worldpop_nga` contains population density data for Nigeria in 2020 from WorldPop

UNICEF MICS survey and GIS data used by this project is openly available but must be downloaded from the MICS website according to the instructions below. Similarly, Giga data on the locations of schools must be accessed through the API as per the instructions below.

## Steps to run code

1. Generate country API key at https://maps.giga.global/docs/explore-api and save this to the environment by creating a new `.Renviron` file with the line
    `GIGAMAPS_SCHOOL_KEY = "[your generated key]"`
or run the following within your R session
    `Sys.setenv(GIGAMAPS_SCHOOL_KEY = "[your_generated_key]")`
2. Download UNICEF MICS data and GIS packages for Nigeria 2021. This data can be publicly accessed via the UNICEF MICS website: https://mics.unicef.org/surveys?display=card&f[0]=round:53&f[1]=region:4131. Three folders must be downloaded and unzipped:
   - MICS datasets (saved as `data/mics/Nigeria MICS6 Datasets.zip`), which contains survey datasets
   - GPS datasets (saved as `data/mics/Nigeria MICS6 2021 spatial data.zip`), which contains anonymised cluster locations and boundary shapefiles. This data is free but may need to be requested before being available.
3. Run `get_school_location.R` script to generate a raster file of school locations.
4. Run `spatial_covariates.R` to generate a combined covariates raster file.
5. Run `models.R` to produce models described in the paper. **Please be aware this script may take some time to run.**
6. Run `vis_model_results.R` to produce visualisations and tables used the paper.

## Outputs

The scripts will save the following outputs within the `/output` folder:
- all plots used in the paper (in the `/plots/paper` folder) as well as plots of the distribution of fixed effect coefficients from Model 2.
- all tables used in the paper (in the `/tables/paper` folder)
- all models as `.rds` objects (in the `/models` folder)
