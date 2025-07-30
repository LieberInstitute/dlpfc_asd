## Adapted from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/gene_set_enrichment.R
## utility file for 13_compare_literature_ASD_genes.R to get OR for ASD DEGs

##explore DE results from scran::pseudoBulkDGE()
de_results_6_k12 ## Model 6 interaction coefficent: diagnosis*expr_chrM_ratio
# List of length 12
# names(12): Sp12D01 Sp12D02 Sp12D03 Sp12D04 ... Sp12D09 Sp12D10 Sp12D11 Sp12D12
colnames(de_results_6_k12$Sp12D08)
#  [1] "source"       "type"         "gene_id"      "gene_version" "gene_name"
#  [6] "gene_type"    "gene_search"  "logFC"        "logCPM"       "F"
# [11] "PValue"       "FDR"

gene_set_enrichment_DE <- function(gene_list,
    fdr_cut = 0.1,
    de_results,
    domain, # = "Sp12D08",
    reverse = FALSE) {
    if (!domain %in% names(de_results)) {
        stop("Selected domain not found in de_results list")
    }

    domain_df <- de_results[[domain]]

    ## Keep only the genes present- clean and match gene IDs
    geneList_present <- lapply(gene_list, function(x) {
        x <- x[!is.na(x)]
        x[x %in% domain_df$gene_id]
    })

    ## warn about low power for small geneLists
    geneList_length <- sapply(geneList_present, length)
    min_genes <- 25
    if (any(geneList_length < min_genes)) {
        warning(
            "Gene list with n < ",
            min_genes,
            " may have low power: ",
            paste(names(geneList_length)[geneList_length < 200], collapse = ", ")
        )
    }

    ## Select direction: reverse = TRUE for downregulated
    if (reverse) {
        sig_genes <- domain_df$FDR < fdr_cut & domain_df$logFC < 0 #downregulated
    } else {
        sig_genes <- domain_df$FDR < fdr_cut & domain_df$logFC > 0 #upregulated
    }

    ## Fisher’s test for each gene set
    tabList <- lapply(geneList_present, function(g) {
        table(Set = factor(domain_df$gene_id %in% g, c(FALSE, TRUE)),
            Sig = factor(sig_genes, c(FALSE, TRUE)))
    })

    enrichList <- lapply(tabList, fisher.test, alternative = "greater")

    enrichTab <- data.frame(
        OR = vapply(enrichList, `[[`, numeric(1), "estimate"),
        Pval = vapply(enrichList, `[[`, numeric(1), "p.value"),
        NumSig = vapply(tabList, function(x)
            x[2, 2], integer(1)),
        SetSize = vapply(geneList_present, length, integer(1)),
        test = domain,
        DEG_regulation = ifelse(reverse, "downregulated", "upregulated"),#"depletion", "enrichment"
        fdr_cut = fdr_cut,
        ID = names(geneList_present),
        stringsAsFactors = FALSE
    )
    rownames(enrichTab) <- NULL
    return(enrichTab)
}

# # to look at just 1 domain of interest:
# gene_set_enrichment_DE(
#     gene_list = asd_sfari_geneList,
#     de_results = de_results_6_k12,
#     domain = "Sp12D08"
# )
asd_sfari_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
        gene_list = asd_sfari_geneList,
        de_results = de_results_6_k12,
        domain = domain#Sp12D08"
    )
    return(result)
}))

asd_sfari_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
        gene_list = asd_sfari_geneList,
        de_results = de_results_6_k12,
        domain = domain,#Sp12D08",
        reverse = TRUE
    )
    return(result)
}))

asd_exome_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = asd_exome_geneList,
    de_results = de_results_6_k12,
    domain = domain#"Sp12D08"
)
    return(result)
}))
asd_exome_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = asd_exome_geneList,
    de_results = de_results_6_k12,
    domain = domain,
    reverse = TRUE
)
    return(result)
}))

pe_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = pe_geneList,
    de_results = de_results_6_k12,
    domain = domain
)
    return(result)
}))
pe_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = pe_geneList,
    de_results = de_results_6_k12,
    domain = domain,
    reverse = TRUE
)
    return(result)
}))

## warning Gene list with n < 25 may have insufficent power for enrichment analysis
twas_asd_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = twas_asd_geneList,
    de_results = de_results_6_k12,
    domain = "Sp12D08"
)
    return(result)
}))

twas_asd_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = twas_asd_geneList,
    de_results = de_results_6_k12,
    domain = domain,
    reverse = TRUE
)
    return(result)
}))

df_sham_ecs_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = df_sham_ecs_geneList,
    de_results = de_results_6_k12,
    domain = domain
)
    return(result)
}))
df_sham_ecs_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = df_sham_ecs_geneList,
    de_results = de_results_6_k12,
    domain = domain,
    reverse = TRUE
)
    return(result)
}))

df_tyssowki_args_enrichment_DE_up <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = df_tyssowki_args_geneList,
    de_results = de_results_6_k12,
    domain = domain
)
    return(result)
}))
df_tyssowki_args_enrichment_DE_down <- do.call(rbind, lapply(names(de_results_6_k12), function(domain) {
    result <- gene_set_enrichment_DE(
    gene_list = df_tyssowki_args_geneList,
    de_results = de_results_6_k12,
    domain = domain,
    reverse = TRUE
)
    return(result)
}))


# ## using source code from https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/gene_set_enrichment.R to print the 2x2 tables used for calculating odds ratio
# my_gene_set_enrichment <- function(
#     gene_list,
#     fdr_cut = 0.1,
#     modeling_results = fetch_data(type = "modeling_results"),
#     model_type = names(modeling_results)[1],
#     reverse = FALSE,
#     return_tables = FALSE   ### NEW argument
# ) {
#     model_results <- modeling_results[[model_type]]
#
#     ## Keep only the genes present
#     geneList_present <- lapply(gene_list, function(x) {
#         x <- x[!is.na(x)]
#         x[x %in% model_results$ensembl]
#     })
#
#     geneList_length <- sapply(geneList_present, length)
#     min_genes <- 25
#     if (any(geneList_length < min_genes)) {
#         warning(
#             "Gene list with n < ",
#             min_genes,
#             " may have insufficent power for enrichment analysis: ",
#             paste(names(geneList_length)[geneList_length < 200], collapse = " ,")
#         )
#     }
#
#     tstats <- model_results[, grep("[f|t]_stat_", colnames(model_results))]
#     colnames(tstats) <- gsub("[f|t]_stat_", "", colnames(tstats))
#
#     if (reverse) {
#         tstats <- tstats * -1
#         if (model_type == "pairwise") {
#             colnames(tstats) <- vapply(strsplit(colnames(tstats), "-"), function(x) {
#                 paste(rev(x), collapse = "-")
#             }, character(1))
#         } else if (model_type == "anova") {
#             stop("reverse = TRUE does not work with model_type = anova",
#                 call. = FALSE)
#         }
#     }
#
#     fdrs <- model_results[, grep("fdr_", colnames(model_results))]
#
#     # To store all tables
#     all_tables <- list()
#
#     enrichTab <- do.call(rbind, lapply(seq_along(tstats), function(i) {
#         layer <- tstats[, i] > 0 & fdrs[, i] < fdr_cut
#         tabList <- lapply(geneList_present, function(g) {
#             table(
#                 Set = factor(model_results$ensembl %in% g, c(FALSE, TRUE)),
#                 Layer = factor(layer, c(FALSE, TRUE))
#             )
#         })
#
#         ##### Save tables
#         all_tables[[colnames(tstats)[i]]] <<- tabList ##global save
#
#         enrichList <- lapply(tabList, fisher.test, alternative = "greater")
#         o <- data.frame(
#             OR = vapply(enrichList, "[[", numeric(1), "estimate"),
#             Pval = vapply(enrichList, "[[", numeric(1), "p.value"),
#             test = colnames(tstats)[i],
#             NumSig = vapply(tabList, function(x)
#                 x[2, 2], integer(1)),
#             SetSize = vapply(geneList_present, length, integer(1)),
#             stringsAsFactors = FALSE
#         )
#         o$ID <- gsub(".odds ratio", "", rownames(o))
#         rownames(o) <- NULL
#         return(o)
#     }))
#
#     enrichTab$model_type <- model_type
#     if (model_type == "enrichment" && reverse) {
#         enrichTab$model_type <- "depletion"
#     }
#     enrichTab$fdr_cut <- fdr_cut
#
#     # Return raw tables
#     if (return_tables) {
#         return(list(results = enrichTab, tables = all_tables))
#     } else {
#         return(enrichTab)
#     }
# }
#
#
# my_asd_sfari_enrichment <- my_gene_set_enrichment(
#     gene_list = asd_sfari_geneList,
#     modeling_results = modeling_results_asd,
#     model_type = "enrichment",
#     return_tables = TRUE
# )
 ## use case example for spatialLIBD::gene_set_enrichment()

########################################################
### ASD DEGS
## #TODO


