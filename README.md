# cl_school_nga_spde
This repository contains code for a project aiming to jointly model the spatial risk of child labour and out-of-school children in Nigeria, using data from UNICEF MICS. Results published in paper *Child labour and out-of-school children in Nigeria: Shared and outcome-specific spatial patterns relative to low household wealth*.

## Contents

This repository contains the following material to reproduce analysis from the paper:
- `get_school_location.R` which obtains school location data from https://maps.giga.global API
- `spatial_covariates.R` which preprocesses all covariates for use in modelling
- `csf/` which contains files to run the three models used in the paper: one with only spatial effects, one with fixed-effect covariates, and one with spatially varying coefficients
- `vis_model_results_plots_only.R` which produces the plots used in the main text of the paper (should be run after model results have been produced)
- `vis_model_results_tabs_only.R` which produces the tables used in the main text of the paper (should be run after model results have been produced)
- `sup_mat/` which produces the output from the supplementary material to the paper

In addition, the following data (downloaded from open access sources) are contained in the `/data` folder:
- `/glad_lulc2019` contains land cover data for Nigeria in 2019 from GLAD: https://storage.googleapis.com/earthenginepartners-hansen/GLCLU_2019/download.html
- `/worldpop_nga` contains population density data for Nigeria in 2020 from WorldPop: https://hub.worldpop.org/geodata/summary?id=42943

UNICEF MICS survey and GIS data used by this project are openly available but must be downloaded from the MICS website according to the instructions below. Similarly, Giga data on the locations of schools must be accessed through the API as per the instructions below.

## Running code

Before running the code, ensure that a Giga API code has been generated and UNICEF MICS data has been downloaded. Generate a country API key at https://maps.giga.global/docs/explore-api and save this to the environment by creating a new `.Renviron` file with the line

    GIGAMAPS_SCHOOL_KEY = "[your generated key]"

or run the following within your R session

    Sys.setenv(GIGAMAPS_SCHOOL_KEY = "[your_generated_key]")

Download UNICEF MICS data and GIS packages for Nigeria 2021. This data can be publicly accessed via the UNICEF MICS website: https://mics.unicef.org/surveys?display=card&f[0]=round:53&f[1]=region:4131. Three folders must be downloaded and unzipped:
   - MICS datasets (saved as `data/mics/Nigeria MICS6 Datasets.zip`), which contains survey datasets
   - GPS datasets (saved as `data/mics/Nigeria MICS6 2021 spatial data.zip`), which contains anonymised cluster locations and boundary shapefiles. This data is free but may need to be requested before being available.

To run the code, open the `cl_school_nga_spde.Rproj` project and run the scripts in the following order:

1. Run `get_school_location.R` script to generate a raster file of school locations.
2. Run `spatial_covariates.R` to generate a combined covariates raster file.
3. In the `csf/` directory, run `prepare.R` once to create data and mesh necessary for running models.
4. In the `csf/` directory, run files ending `_fit.R` to fit models and files ending `_pred.R` to generate estimates.
5. In the `csf/` directory, run `svc_model_coef.R` to generate coefficient estimates for the SVC model.
5. Run `vis_model_results_plots_only.R` and `vis_model_results_tabs_only.R` to produce visualisations and tables used the paper.

## Outputs

The scripts will save the following outputs within the `/output` folder:
- all plots used in the paper (in the `/plots/paper` folder) as well as plots of the distribution of fixed effect coefficients from Model 2.
- all tables used in the paper (in the `/tables/paper` folder)
- all models as `.rds` objects (in the `/models` folder)
- data downloaded from the Giga API and formatted spatial covariate raster files (in the `/data` folder)
