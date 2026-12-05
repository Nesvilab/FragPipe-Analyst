# Load the app's libraries and functions exactly as the Shiny app does.
# global.R sources R/*.R with paths relative to the project root.
local({
  root <- normalizePath(file.path(testthat::test_path(), "..", ".."))
  old_wd <- setwd(root)
  on.exit(setwd(old_wd))
  suppressMessages(suppressWarnings(source("global.R", local = globalenv())))
})
