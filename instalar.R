# Abra garmaflex.Rproj no RStudio e execute source("instalar.R").
# Em outro editor, use a pasta que contém DESCRIPTION como diretório de trabalho.
local({
  pasta <- normalizePath(".", winslash = "/", mustWork = TRUE)
  if (!file.exists("DESCRIPTION") || !dir.exists("R") ||
      read.dcf("DESCRIPTION")[1, "Package"] != "garmaflex") {
    stop("Abra o projeto garmaflex.Rproj ou selecione a pasta do pacote.")
  }
  if ("garmaflex" %in% loadedNamespaces()) {
    stop("Reinicie a sessão do R antes de reinstalar o garmaflex.")
  }

  # Somente a dependência externa pode precisar de acesso à internet.
  if (!requireNamespace("gamlss.dist", quietly = TRUE)) {
    install.packages("gamlss.dist", repos = "https://cloud.r-project.org")
  }
  if (!requireNamespace("gamlss.dist", quietly = TRUE)) {
    stop("Confira a instalação de gamlss.dist antes de continuar.")
  }

  # Instale diretamente da pasta. O R cuida do NAMESPACE e das páginas de ajuda.
  withCallingHandlers(
    install.packages(pasta, repos = NULL, type = "source"),
    warning = function(w) {
      if (grepl("garmaflex", conditionMessage(w), fixed = TRUE))
        stop(conditionMessage(w), call. = FALSE)
    }
  )
  library(garmaflex)
  stopifnot(as.character(packageVersion("garmaflex")) ==
              read.dcf("DESCRIPTION")[1, "Version"])
  message("garmaflex ", packageVersion("garmaflex"), " instalado e carregado.")
})
