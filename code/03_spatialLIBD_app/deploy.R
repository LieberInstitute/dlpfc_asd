library("rsconnect")
library("here")

## Or you can go to your shinyapps.io account and copy this
## Here we do this to keep our information hidden.
# load(here("code", "03_spatialLIBD_app", ".deploy_info.Rdata"), verbose = TRUE)
# rsconnect::setAccountInfo(
#     name = deploy_info$name,
#     token = deploy_info$token,
#     secret = deploy_info$secret
# )

## You need this to enable shinyapps to install Bioconductor packages
options(repos = BiocManager::repositories())
# getOption("repos") # 'getOption("repos")' replaces Bioconductor standard repositories

## Deploy the app, that is, upload it to shinyapps.io
rsconnect::deployApp(
    appDir = here("code", "03_spatialLIBD_app"),
    appFiles = c(
        "app.R",
        "QC_probe_test_spe_raw_app.rds",
        withr::with_dir(here("code", "03_spatialLIBD_app"), dir("www", full.names = TRUE))
    ),
    appName = "DLPFC_asd_raw-1",
    account = "libd",
    server = "shinyapps.io"
)

## To deploy to https://conn1.libd.org/

rsconnect::deployApp(
    appDir = here("code", "03_spatialLIBD_app"),
    appFiles = c(
        "app.R",
        withr::with_dir(here("code", "03_spatialLIBD_app"), dir("www", full.names = TRUE))
    ),
    appName = "DLPFC_asd_raw",
    account = "lcollado",
    server = "conn1.libd.org"
)
