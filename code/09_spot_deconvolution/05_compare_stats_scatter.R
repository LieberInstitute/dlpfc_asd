library("dplyr")
library("tidyr")
library("ggplot2")
library("ggrepel")
library("rlang")
library("here")


compare_two_dge <- function(dge_x, dge_y,
                            label_x, label_y,
                            id_col = "EnsemblID",
                            stat_col = "logFC", 
                            fdr_col  = "FDR",
                            fdr_cut  = 0.2,
                            top_n = 30) {

    dx <- as.data.frame(dge_x)
    dy <- as.data.frame(dge_y)

    # Handle ID column fallback
    if (!(id_col %in% names(dx)) || !(id_col %in% names(dy))) {
        if ("gene_name" %in% names(dx) && "gene_name" %in% names(dy)) {
            id_col <- "gene_name"
        } else {
            dx$id <- rownames(dx); dy$id <- rownames(dy); id_col <- "id"
            if (anyNA(dx[[id_col]]) || anyNA(dy[[id_col]])) stop("No suitable ID column found.")
        }
    }

    keep_name <- "gene_name" %in% names(dx)

    sx <- dx |>
        select(all_of(c(id_col, stat_col, fdr_col, if (keep_name) "gene_name"))) |>
        rename_with(~"id", all_of(id_col)) |>
        rename_with(~"stat_x", all_of(stat_col)) |>
        rename_with(~"fdr_x", all_of(fdr_col))

    sy <- dy |>
        select(all_of(c(id_col, stat_col, fdr_col, if (keep_name) "gene_name"))) |>
        rename_with(~"id", all_of(id_col)) |>
        rename_with(~"stat_y", all_of(stat_col)) |>
        rename_with(~"fdr_y", all_of(fdr_col))

    m <- inner_join(sx, sy, by = "id") |>
        filter(is.finite(stat_x), is.finite(stat_y))
    
    if (!"gene_name" %in% names(m)) {
        m$gene_name <- m$id
    }

    lab_x <- sprintf("%s FDR<%.2g", label_x, fdr_cut)
    lab_y <- sprintf("%s FDR<%.2g", label_y, fdr_cut)

    # DE classification
    m <- m |>
        mutate(
          diff_diag = abs(stat_x - stat_y),
          DE_class = case_when(
            fdr_x < fdr_cut & fdr_y < fdr_cut ~ "sig_both",
            fdr_x < fdr_cut ~ lab_x,
            fdr_y < fdr_cut ~ lab_y,
            TRUE ~ "None"
          )
        )

    # Spearman correlation
    cor_res <- suppressWarnings(cor.test(m$stat_x, m$stat_y, method = "spearman", exact = FALSE))
    anno <- sprintf("rho=%.2f, p=%s, n=%d",
                    unname(cor_res$estimate),
                    formatC(cor_res$p.value, format = "g", digits = 2),
                    nrow(m))

    pal <- c("sig_both" = "purple", "None" = "grey70")
    pal[lab_x] <- "blue"
    pal[lab_y] <- "red"

    # Select farthest points
    top_red <- m |>
        filter(DE_class != "None") |>           # exclude grey points
        arrange(desc(diff_diag)) |>
        head(top_n)

    label_col <- if (keep_name) "gene_name" else "id"

    # Plot
    p <- ggplot(m, aes(x = stat_x, y = stat_y, color = DE_class)) +
        geom_point(alpha = 0.5, size = 0.6) +
        geom_abline(linetype = "dashed") +
        annotate("label", x = -Inf, y = Inf, label = anno,
                 hjust = "inward", vjust = "inward", alpha = 0.7, size = 3) +
        scale_color_manual(values = pal) +
        labs(title = sprintf("%s vs %s", label_x, label_y),
             x = sprintf("%s (%s)", stat_col, label_x),
             y = sprintf("%s (%s)", stat_col, label_y)) +
        theme_bw() + theme(legend.position = "bottom") +
        ggrepel::geom_text_repel(
            data = top_red,
            aes(label = .data[[label_col]]),
            size = 2.5,
            max.overlaps = 10
        )

    list(plot = p, cor = cor_res, data = m)
}


#### Set up dirs ####
cell_type_col <- "cellType_broad_hc"
data_dir <- here("processed-data", "09_spot_deconvolution", "03_results_RCTD", cell_type_col)
plot_dir <- here("plots", "09_spot_deconvolution", "05_make_scatter_plots", cell_type_col)
if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
de_neu_6 <- readRDS(file.path(data_dir,"de_neuropil_6_k12.rds"))
de_non_neu_6 <- readRDS(file.path(data_dir,"de_non_neuropil_6_k12.rds"))

data_dir_global_pseudobulk <- here("processed-data", "06_differential_expression", "03_pseudoBulkDGE","test_probeset", "redefine_models")
deg_model6 <- readRDS(file.path(data_dir_global_pseudobulk, "de_results_6_k12.rds"))

# Scatter plots for all pairs
res_neu_vs_global <- compare_two_dge(de_neu_6$Sp12D08, deg_model6$Sp12D08, "neuropil", "global")
res_neu_vs_non    <- compare_two_dge(de_neu_6$Sp12D08, de_non_neu_6$Sp12D08, "neuropil",  "non-neuropil")
res_non_vs_global <- compare_two_dge(de_non_neu_6$Sp12D08, deg_model6$Sp12D08, "non-neuropil", "global")


# Save plots logFC
ggsave(filename = here(plot_dir, "neuropil_vs_global_logFC_scatter_fdr2.png"),
       plot = res_neu_vs_global$plot, width = 7, height = 6, dpi = 300)

ggsave(filename = here(plot_dir, "neuropil_vs_non_neuropil_logFC_scatter_fdr2.png"),
       plot = res_neu_vs_non$plot, width = 7, height = 6, dpi = 300)

ggsave(filename = here(plot_dir, "non_neuropil_vs_global_logFC_scatter_fdr2.png"),
       plot = res_non_vs_global$plot, width = 7, height = 6, dpi = 300)

# Save plots F-stats
ggsave(filename = here(plot_dir, "neuropil_vs_global_F_scatter_fdr2.png"),
       plot = res_neu_vs_global$plot, width = 7, height = 6, dpi = 300)

ggsave(filename = here(plot_dir, "neuropil_vs_non_neuropil_F_scatter_fdr2.png"),
       plot = res_neu_vs_non$plot, width = 7, height = 6, dpi = 300)

ggsave(filename = here(plot_dir, "non_neuropil_vs_global_F_scatter_fdr2.png"),
       plot = res_non_vs_global$plot, width = 7, height = 6, dpi = 300)

# Correlation results
res_neu_vs_global$cor
res_neu_vs_non$cor

