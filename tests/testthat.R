library(testthat)
library(moleculaR)
# Check installs live in a temporary library. Caller-started Snow workers must
# see that exact package, not an older development install or only dependencies.
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
Sys.setenv(RENV_CONFIG_AUTOLOADER_ENABLED = "FALSE")
test_check("moleculaR")
