


# Directories -------------------------------------------------------------

PROJECT_ROOT <- normalizePath(Sys.getenv("PROJECT_ROOT", unset = getwd()), mustWork = TRUE)

DATA_DIR <- file.path(PROJECT_ROOT, "data")

WORK_DIR <- Sys.getenv("MODEL_WORKDIR", unset = getwd())
#WORK_DIR <- Sys.getenv("MODEL_WORKDIR", unset = file.path(path.expand("~/scratch"), "cl_school_nga_spde"))

DERIVED_DIR <- file.path(WORK_DIR, "output", "data", "csf")
FIT_DIR <- file.path(WORK_DIR, "output", "models", "csf")
PRED_DIR <- file.path(WORK_DIR, "output", "models", "csf")

dir.create(DERIVED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PRED_DIR, recursive = TRUE, showWarnings = FALSE)

# Spatial settings -------------------------------------------------------

# WGS 84 / UTM zone 32N, with coordinates expressed in kilometres
CRS_MODEL <- "+proj=utm +zone=32 +datum=WGS84 +units=km +no_defs +type=crs"
# 
# URBAN_BUFFER_KM <- 2
# RURAL_BUFFER_KM <- 5
# 
# MESH_MAX_EDGE_KM <- c(50, 75)
# MESH_CUTOFF_KM <- 10
# 
# PRIOR_RANGE <- c(1000, 0.5)
# PRIOR_SIGMA <- c(10, 0.01)


# Threads -----------------------------------------------------------------

N_INLA_THREADS <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
INLA_THREADS <- paste0(N_INLA_THREADS, ":1")
N_PRED_SAMPLES <- as.integer(
  Sys.getenv("N_PRED_SAMPLES", unset = "500")
)
