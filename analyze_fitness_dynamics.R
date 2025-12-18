## ------------------------------------------------------------------
##  analyze_fitness_dynamics.R
## ------------------------------------------------------------------

get_script_path <- function() {
  if (requireNamespace("knitr", quietly = TRUE)) {
    f <- knitr::current_input()
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f)))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    f <- rstudioapi::getSourceEditorContext()$path
    if (!is.null(f) && nzchar(f)) return(dirname(normalizePath(f)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) && nzchar(f)) return(dirname(normalizePath(f)))
  getwd()
}

load_db_vars <- function(filepath) {
  if (!file.exists(filepath)) stop(sprintf("Error: File '%s' does not exist.", filepath))
  lines <- tryCatch(readLines(filepath, warn = FALSE), error = function(e) stop("Read failed"))
  valid_lines <- lines[grepl("^[A-Za-z_][A-Za-z0-9_]*=.+$", lines)]
  kv_pairs <- strsplit(valid_lines, "=", fixed = TRUE)
  keys   <- vapply(kv_pairs, `[`, "", 1)
  values <- vapply(kv_pairs, `[`, "", 2)
  setNames(values, keys)
}


analyze_fitness <- function(param_json_path, db_creds_path, output_csv = "data/fitness_dynamics_metrics.csv", diagnostic_pdf = "Figures/fitness_diagnostics.pdf", recovery_plot_png = "Figures/fitness_recovery_trends.png") {
    
    suppressPackageStartupMessages({
        library(RMySQL)
        library(jsonlite)
        library(dplyr)
        library(stringr)
        library(strucchange) 
        library(tidyr)
        library(ggplot2)
    })
    
    config  <- fromJSON(param_json_path, flatten = FALSE, simplifyVector = FALSE)
    dbvars  <- load_db_vars(db_creds_path)
    
    db <- dbConnect(MySQL(), host=dbvars["HOST"], user=dbvars["USER"], password=dbvars["PASSWORD"], dbname=dbvars["DBNAME"])
    
    raw_passaging <- dbGetQuery(db, config$database$queries$passaging_query)
    raw_media     <- dbGetQuery(db, config$database$queries$media_query)
    
    filters <- config$filters[[1]]$ranges
    
    recover_lineage <- function(row, data) {
        current_id <- row$last
        lineage <- c(current_id)
        while (!is.na(current_id) && current_id != row$first) {
            parent <- data$passaged_from_id1[which(data$id == current_id)]
            if (length(parent) == 0) stop(paste("Broken lineage:", row$last))
            lineage <- c(parent, lineage)
            current_id <- parent
        }
        seeding_lineage <- lineage[data$event[match(lineage, data$id)] == "seeding"]
        
        do.call(rbind, lapply(seq_along(seeding_lineage), function(i) {
            dfi <- data[data$id %in% seeding_lineage[i] | data$passaged_from_id1 %in% seeding_lineage[i], ]
            dfi$adjPass <- i
            dfi$date <- as.Date(dfi$date)
            dfi$num_date <- as.numeric(dfi$date) # Keep absolute date numeric first
            
            if (nrow(dfi) < 2) {
                dfi$g <- NA 
                dfi$g_r2 <- NA
            } else {
                # Fit per-passage growth relative to the start of THAT passage
                passage_time <- dfi$num_date - min(dfi$num_date)
                fit <- lm(log(pmax(1, dfi$correctedCount)) ~ passage_time)
                dfi$g <- coef(fit)[2]
                dfi$g_r2 <- summary(fit)$r.squared 
            }
            dfi$label_value <- row$label
            return(dfi)
        }))
    }
    
    df_list <- lapply(seq_along(filters), function(i) recover_lineage(filters[[i]], raw_passaging))
    df <- do.call(rbind, df_list)
    
    # 1. Move replicate definition UP (Must happen before grouping)
    df_passages <- df %>%
        filter(event == "seeding") %>%
        # DEFINE REPLICATE HERE
        mutate(replicate = map_ids_to_lineage(id)$lineage_id_clean) %>% 
        left_join(raw_media, by = c("media" = "id")) %>%
        
        # 2. Arrange by Replicate first, then Date
        arrange(label_value, replicate, date) %>%
        
        # 3. Calculate Epochs *PER REPLICATE*
        # This prevents Rep B comparing its media to Rep A
        group_by(label_value, replicate) %>% 
        mutate(
            prev_media = lag(media),
            is_new_epoch = (media != prev_media) | is.na(prev_media),
            epoch_id = cumsum(is_new_epoch)
        ) %>%
        
        # 4. Calculate Passage Number *PER REPLICATE* and Epoch
        # This ensures every replicate starts at 0 for every new epoch
        group_by(label_value, replicate, epoch_id) %>% 
        mutate(
            passage_number = row_number() - 1,  # Now correctly resets for every replicate
            plot_group = paste(label_value, "Epoch", epoch_id, sep=" - ")
        ) %>%
        ungroup()
    
    
    
    df_passages <- df_passages %>%
        group_by(label_value) %>%
        mutate(
            plot_group = factor(
                plot_group,
                levels = unique(plot_group[order(epoch_id)])
            )
        ) %>%
        ungroup()
    
    lineage_metrics <- df_passages %>%
        group_by(label_value, replicate, epoch_id) %>%
        summarise(
            media_id = first(media),
            n_passages = n(),
            g_start = first(g),
            g_end_of_epoch = last(g),
            R_rec = if (n() > 2) coef(lm(g ~ passage_number))[2] else NA,
            
            n_breakpoints =
                if (n() > 4) {
                    tryCatch({
                        bp <- breakpoints(g ~ 1, breaks = 2)
                        if (is.na(bp$breakpoints[1])) 0 else length(bp$breakpoints)
                    }, error = function(e) 0)
                } else {
                    0
                }
        ) %>%
        ungroup() %>%
        arrange(label_value, replicate, epoch_id) %>%
        group_by(label_value, replicate) %>%
        mutate(
            baseline_g = lag(g_end_of_epoch),
            delta_F_init = (g_start - baseline_g) / baseline_g
        ) %>%
        ungroup()
    
    
    
    write.csv(lineage_metrics, output_csv, row.names = FALSE)
    
    # --- DIAGNOSTIC PLOTS ---
    pdf(diagnostic_pdf, width=10, height=8)
    
    # Updated P1 to reflect new baseline logic
    p1 <- ggplot(lineage_metrics, aes(x=baseline_g, y=delta_F_init)) +
        geom_point(alpha=0.6) +
        labs(title="Stability Check: Baseline Growth (Last of Prev Epoch) vs. Deficit",
             x="Baseline Growth Rate (g_end_prev)", y="Calculated Deficit (Delta F)") +
        theme_minimal()
    print(p1)
    
    p2 <- ggplot(df_passages, aes(x=num_date, y=g, color=as.factor(epoch_id))) +
        geom_line(alpha=0.5) + geom_point() +
        facet_wrap(~label_value, scales="free") +
        labs(title="Growth Rate Trajectories by Lineage",
             x="Absolute Date (Numeric)", y="Growth Rate (g)", color="Epoch") +
        theme_minimal()
    print(p2)
    
    p3 <- ggplot(df_passages, aes(x=g_r2)) +
        geom_histogram(bins=20, fill="steelblue", color="white") +
        labs(title="Quality of Per-Passage Growth Fits",
             x="R-squared of Exponential Fit", y="Count") +
        theme_minimal()
    print(p3)
    
    dev.off()
    
    
    # Build list of model fits per plot group
    model_stats <- df_passages %>%
        group_by(plot_group) %>%
        do({
            fit <- fit_best_model(.)
            
            # If no model could be fit → return a row of NA values
            grid <- data.frame(
                passage_number = NA,
                g_pred = NA,
                plot_group = unique(.$plot_group),
                model_type = "none",
                r2 = NA,
                p_curve = NA,
                p_break = NA
            )
            
            # Otherwise, build prediction grid
            if (!(is.null(fit) || is.null(fit$model) )) {
                grid <- data.frame(
                    passage_number = seq(
                        min(.$passage_number),
                        max(.$passage_number),
                        length.out = 100
                    )
                )
                
                # Predict safely
                grid$g_pred <- tryCatch(
                    predict(fit$model, newdata = grid),
                    error = function(e) rep(NA, nrow(grid))
                )
                
                grid$plot_group <- unique(.$plot_group)
                grid$model_type <- fit$type
                grid$r2 <- fit$r2
                grid$p_curve <- fit$p_curve
                grid$p_break <- fit$p_break
            }
            grid
        }) %>%
        ungroup()
    
    
    panel_labels <- model_stats %>%
        distinct(plot_group, .keep_all = TRUE) %>%
        group_by(plot_group) %>%
        summarise(
            models_found = paste(sort(unique(model_type)), collapse = "/"),
            mean_r2 = mean(r2, na.rm = TRUE),
            mean_p_curve = mean(p_curve, na.rm = TRUE),
            
            label = case_when(
                # Linear
                models_found == "Linear" ~ sprintf("Linear\nAvg R² = %.2f", mean_r2),
                
                # Quadratic
                models_found == "Quadratic" ~ sprintf("Quadratic\nAvg R² = %.2f\np_curve = %.3g", mean_r2, mean_p_curve),
                
                # Cubic (New)
                models_found == "Cubic" ~ sprintf("Cubic\nAvg R² = %.2f\np_curve = %.3g", mean_r2, mean_p_curve),
                
                # Saturation (New)
                models_found == "Saturation" ~ sprintf("Saturation\nAvg R² = %.2f", mean_r2),
                
                # Mixed
                TRUE ~ sprintf("Mixed (%s)\nAvg R² = %.2f", models_found, mean_r2)
            )
        )
    
    
    # --- RECOVERY TREND PLOT (PAGINATED: MAX 9 PER PAGE) ---
    
    png(recovery_plot_png, width=18, height=10, units = "in", res=300) # Good size for 3x3
    
    # 1. Get unique plot groups (Facet panels)
    unique_groups <- unique(df_passages$plot_group)
    n_groups <- length(unique_groups)
    
    # 2. Define page parameters
    plots_per_page <- 24
    n_pages <- ceiling(n_groups / plots_per_page)
    
    cat(sprintf("\nGenerating %d pages of plots (%d total panels)...\n", n_pages, n_groups))
    
    for (i in 1:n_pages) {
        # Calculate start/end indices for this page
        start_idx <- (i - 1) * plots_per_page + 1
        end_idx <- min(i * plots_per_page, n_groups)
        
        # Subset data for ONLY these groups
        page_groups <- unique_groups[start_idx:end_idx]
        df_page <- df_passages %>% filter(plot_group %in% page_groups)
        
        # Create the plot for this page
        # Merge annotations into df_page so facetting works cleanly
        df_page_annot <- df_page %>% left_join(panel_labels, by="plot_group")
        
        df_page_annot <- df_page %>% left_join(panel_labels, by="plot_group")
        
        p_page <- ggplot() +
            
            # Raw points colored by replicate
            geom_point(data=df_page,
                       aes(x=passage_number, y=g, color=replicate),
                       alpha=0.7, size=2) +
            
            # Model fit overlay
            geom_line(data=model_stats %>% filter(plot_group %in% page_groups),
                      aes(x=passage_number, y=g_pred),
                      linewidth=1.2) +
            
            # Annotation labels inside facets
            geom_text(data=df_page_annot %>% distinct(plot_group, label),
                      aes(x=-Inf, y=Inf, label=label),
                      hjust=-0.1, vjust=1.2, size=2.5, color="black") +
            
            facet_wrap(~ plot_group, scales="free", ncol=6, nrow=4) +
            
            labs(title=sprintf("Fitness Recovery Trends per Epoch (Page %d of %d)", i, n_pages),
                 subtitle="AIC-selected Linear/Quadratic/Piecewise fits | Replicates colored",
                 x="Passages within Epoch", y="Growth Rate (g)",
                 color="Replicate") +
            
            theme_bw(base_size = 12)
        
        
        
        
        print(p_page)
    }
    
    dev.off()
    cat(sprintf("\nRecovery trend plot saved to: %s\n", recovery_plot_png))
    
    
    # --- REPORT ---
    cat("\n=== MANUSCRIPT REPORT ===\n")
    stress_epochs <- lineage_metrics %>% filter(epoch_id > 1, delta_F_init < 0)
    
    cat(sprintf("\n--- Initial Fitness Deficit ---\n"))
    if(nrow(stress_epochs) > 0) {
        mean_val <- mean(stress_epochs$delta_F_init, na.rm = TRUE) * 100
        min_val  <- min(stress_epochs$delta_F_init, na.rm = TRUE) * 100
        max_val  <- max(stress_epochs$delta_F_init, na.rm = TRUE) * 100
        cat(sprintf("Mean deficit: %.1f%%\n", mean_val))
        cat(sprintf("Range: %.1f%% – %.1f%%\n", min_val, max_val))
    } else {
        cat("N/A (No valid stress epochs detected)\n")
    }
    
    recovery_epochs <- lineage_metrics %>% filter(R_rec > 0)
    cat(sprintf("\n--- Rate of Recovery ---\n"))
    if(nrow(recovery_epochs) > 0) {
        max_rec <- max(recovery_epochs$R_rec, na.rm = TRUE)
        mean_rec <- mean(recovery_epochs$R_rec, na.rm = TRUE)
        cat(sprintf("Max Recovery: %.4f passage^-1\n", max_rec))
        cat(sprintf("Mean Recovery: %.4f passage^-1\n", mean_rec))
    } else {
        cat("N/A (No positive recovery)\n")
    }
    
    stepwise_lineages <- lineage_metrics %>% 
        group_by(label_value) %>%
        summarise(has_plateaus = any(n_breakpoints > 0)) %>%
        filter(has_plateaus == TRUE)
    
    cat(sprintf("\n--- Stepwise Plateaus ---\n"))
    cat(sprintf("Lineages with plateaus: %d out of %d\n", nrow(stepwise_lineages), length(unique(lineage_metrics$label_value))))
    return(list(df_passages=df_passages,model_stats=model_stats))
}
