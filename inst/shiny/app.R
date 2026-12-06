# app.R
#
# The AutoSpectral app. Start it with AutoSpectral::launch.autospectral.app().
#
# The page modules in modules/ are sourced into an environment whose parent
# is the AutoSpectral namespace, so they call the package's own functions
# (exported and internal) directly.

library( shiny )

app.env <- new.env( parent = asNamespace( "AutoSpectral" ) )
for ( f in sort( list.files( "modules", pattern = "\\.R$", full.names = TRUE ) ) )
  sys.source( f, envir = app.env )

shinyApp( ui = app.env$app.ui(), server = app.env$app.server )
