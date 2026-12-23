setwd("C:/Users/WKU/OneDrive/Desktop/Alex Oct16")

SEED_MAIN <- 20261202L
N_BOOT    <- 1000L
N_WORKERS <- 1L
DATA_FILE <- "C:/Users/WKU/OneDrive/Desktop/Alex Oct16/My YC Data/Mydata35700.csv"

if (!file.exists(DATA_FILE)) {
  stop("CSV not found at: ", DATA_FILE,
       "\nCheck the exact folder/file name with list.files('C:/Users/WKU/OneDrive/Desktop/Alex Oct16', recursive = TRUE)")
}

source("R00_config_and_data.R")
source("R01_pipeline_and_models.R")
source("R02_tables_and_figures.R") 


### saving & reopen the R console to save time!

save.image("C:/Users/WKU/OneDrive/Desktop/Alex Oct16/run_all.RData")
savehistory("C:/Users/WKU/OneDrive/Desktop/Alex Oct16/run.all.Rhistory")
