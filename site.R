# site.R: gera o site do garmaflex em docs/ com altdoc + Quarto.
# Como usar no RStudio, com o projeto aberto:
#   1) reinicie o R (Ctrl+Shift+F10)
#   2) source("site.R")

pacotes <- c("altdoc", "quarto", "knitr", "rmarkdown", "gamlss.dist", "mgcv")
faltam <- pacotes[!vapply(pacotes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltam)) install.packages(faltam)

if (is.null(quarto::quarto_path())) {
  stop("Quarto nao encontrado. Instale em https://quarto.org/docs/download/")
}

# As paginas executam o codigo do pacote instalado: instale a versao atual.
if ("garmaflex" %in% loadedNamespaces()) unloadNamespace("garmaflex")
install.packages(".", repos = NULL, type = "source")

# Na primeira vez, o altdoc cria a pasta altdoc/ com as configuracoes do site.
if (!file.exists("altdoc/quarto_website.yml")) {
  altdoc::setup_docs(tool = "quarto_website")
}

# Atualiza a versao mostrada na pagina inicial a partir do DESCRIPTION.
versao <- read.dcf("DESCRIPTION", "Version")[1]
leia <- readLines("README.md", encoding = "UTF-8")
leia <- sub('(<b class="versao">)[^<]*', paste0("\\1", versao), leia)
writeLines(leia, "README.md", useBytes = TRUE)

altdoc::render_docs(verbose = TRUE)
invisible(file.create("docs/.nojekyll"))  # GitHub Pages publica os arquivos como estao

# Avisa se algum bloco de codigo das paginas terminou em erro.
paginas <- list.files("docs", "[.]html$", recursive = TRUE, full.names = TRUE)
com_erro <- Filter(function(p) any(grepl("cell-output-error", readLines(p, warn = FALSE))), paginas)
if (length(com_erro)) warning("Paginas com erro no codigo: ", paste(com_erro, collapse = ", "))

altdoc::preview_docs()
