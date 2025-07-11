## using source code from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/gene_set_enrichment.R to print the 2x2 tables used for calculating odds ratio
#

my_gene_set_enrichment <- function(
    gene_list,
    fdr_cut = 0.1,
    modeling_results = fetch_data(type = "modeling_results"),
    model_type = names(modeling_results)[1],
    reverse = FALSE,
    return_tables = FALSE   ### NEW argument
) {
    model_results <- modeling_results[[model_type]]

    ## Keep only the genes present
    geneList_present <- lapply(gene_list, function(x) {
        x <- x[!is.na(x)]
        x[x %in% model_results$ensembl]
    })

    geneList_length <- sapply(geneList_present, length)
    min_genes <- 25
    if (any(geneList_length < min_genes)) {
        warning(
            "Gene list with n < ",
            min_genes,
            " may have insufficent power for enrichment analysis: ",
            paste(names(geneList_length)[geneList_length < 200], collapse = " ,")
        )
    }

    tstats <- model_results[, grep("[f|t]_stat_", colnames(model_results))]
    colnames(tstats) <- gsub("[f|t]_stat_", "", colnames(tstats))

    if (reverse) {
        tstats <- tstats * -1
        if (model_type == "pairwise") {
            colnames(tstats) <- vapply(strsplit(colnames(tstats), "-"), function(x) {
                paste(rev(x), collapse = "-")
            }, character(1))
        } else if (model_type == "anova") {
            stop("reverse = TRUE does not work with model_type = anova",
                call. = FALSE)
        }
    }

    fdrs <- model_results[, grep("fdr_", colnames(model_results))]

    # To store all tables
    all_tables <- list()

    enrichTab <- do.call(rbind, lapply(seq_along(tstats), function(i) {
        layer <- tstats[, i] > 0 & fdrs[, i] < fdr_cut
        tabList <- lapply(geneList_present, function(g) {
            table(
                Set = factor(model_results$ensembl %in% g, c(FALSE, TRUE)),
                Layer = factor(layer, c(FALSE, TRUE))
            )
        })

        ##### Save tables
        all_tables[[colnames(tstats)[i]]] <<- tabList ##global save

        enrichList <- lapply(tabList, fisher.test, alternative = "greater")
        o <- data.frame(
            OR = vapply(enrichList, "[[", numeric(1), "estimate"),
            Pval = vapply(enrichList, "[[", numeric(1), "p.value"),
            test = colnames(tstats)[i],
            NumSig = vapply(tabList, function(x)
                x[2, 2], integer(1)),
            SetSize = vapply(geneList_present, length, integer(1)),
            stringsAsFactors = FALSE
        )
        o$ID <- gsub(".odds ratio", "", rownames(o))
        rownames(o) <- NULL
        return(o)
    }))

    enrichTab$model_type <- model_type
    if (model_type == "enrichment" && reverse) {
        enrichTab$model_type <- "depletion"
    }
    enrichTab$fdr_cut <- fdr_cut

    # Return raw tables
    if (return_tables) {
        return(list(results = enrichTab, tables = all_tables))
    } else {
        return(enrichTab)
    }
}


my_asd_sfari_enrichment <- my_gene_set_enrichment(
    gene_list = asd_sfari_geneList,
    modeling_results = modeling_results_asd,
    model_type = "enrichment",
    return_tables = TRUE
)

########################################################
### ASD DEGS
## #TODO
# filter each gene set to only include genes in the universe
geneList_present <- lapply(geneList, function(g) {
  g <- g[!is.na(g)]
  intersect(g, gene_universe_6_k12_D08)
})

deg_genes <- deg_model6$EnsemblID
# Gene universe: all tested genes for Sp12D08 with non-NA PValue
gene_universe <- gene_universe_6_k12_D08

# creating named logical vector indicating DEG status for each gene in universe
gene_status <- setNames(rep(FALSE, length(gene_universe)), gene_universe)
gene_status[deg_genes] <- TRUE


# build 2x2 contingency tables and run Fisher's tests
tabList <- lapply(geneList_present, function(g) {
  table(
    Set = factor(names(gene_status) %in% g, levels = c(FALSE, TRUE)),
    DEG = factor(gene_status, levels = c(FALSE, TRUE))
  )
})

enrichList <- lapply(tabList, fisher.test)

# Extract odds ratios, p-values, and number of DE genes per gene set
enrich_df <- data.frame(
  OR     = sapply(enrichList, function(x) x$estimate),
  Pval   = sapply(enrichList, function(x) x$p.value),
  NumSig = sapply(tabList, function(tbl) tbl[2, 2])
)

rownames(enrich_df) <- names(geneList_present)
enrich_df$log2OR <- log2(enrich_df$OR)
enrich_df$Layer  <- "L4/5"

#view results
head(enrich_df)


