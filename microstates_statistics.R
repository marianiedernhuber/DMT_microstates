setwd( "/Users/marianiedernhuber/Dropbox/neuroscience/projects/disemb_project/")
packages_to_load <- c("ARTool", "emmeans", "multcomp", "rcompanion", "ggplot2",
                      "psych", "knitr", "lsmeans", "ggsignif", "viridis",
                      "R.matlab", "viridisLite", "grid", "RColorBrewer",
                      "scales", "lattice", "dplyr", "tidyr", "ggdist", "gghalves",
                      "gridExtra", "stringr", "cowplot", "gridGraphics", "reshape",
                      "purrr", "broom", "gt", "kableExtra", "tinytex", "officer", "flextable")

for (pkg in packages_to_load) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}

# --- read text
# read microstate parameters 

# - input 
# tf ~ character: text filename 
readdat <- function(tf){
  dat <- as.numeric(unlist(read.delim(tf, sep = ',', header = FALSE)))
  dat <- dat[!is.na(dat)]
  return(dat)
}

# --- run_getstats
# run non-parametric ANOVA for a main effect parameter

# - input 
# thiscond ~ character: condition name 

# - output 
# ~ data frame: formatted test results 

run_getstats <- function(thiscond){
  files = list.files("microstates_statistics", full.names = TRUE)
  thesefiles <- files[grepl(paste0('_', thiscond), files)]
  
  out_list <- tryCatch(lapply(thesefiles, readdat), error = function(e) NULL)
  if (is.null(out_list) || length(out_list) < 3) {
    warning(paste("Could not find all 3 data files for parameter:", thiscond)); return(NULL)
  }
  
  subject_counts <- sapply(out_list, length)
  if (length(unique(subject_counts)) > 1) {
    stop(paste0("\n\nERROR: subject count for '", thiscond, "'.\n",
                "Non-numeric data or missing rows in:\n",
                paste(thesefiles, collapse = "\n"), "\n"))
  }
  out <- do.call(cbind, out_list)
  
  Condition = as.factor(c(rep("DMT" , dim(out)[1]), rep("harmine", dim(out)[1]), rep("placebo", dim(out)[1])))
  Dat = as.numeric(as.vector(out))
  Subjects = as.factor(rep(1:dim(out)[1], dim(out)[2]))
  Data = data.frame(thiscond, Condition, Dat, Subjects)
  
  model <- art(Dat ~ Condition + Error(Subjects), data=Data)
  a_out <- anova(model)
  
  return(data.frame(
    TestName = thiscond,
    TestType = "Main Effect",
    df = a_out$Df[1],
    df.res = a_out$Df.res,
    F.value = a_out$`F value`[1],
    p.value = a_out$`Pr(>F)`[1]
  ))
}

# --- run_stats_pm
# run non-parametric ANOVA for a per-map parameter

# - input 
# thiscond_file ~ character: filename 

# - output 
# ~ data frame: formatted test results 
run_stats_pm <- function(thiscond_file) {
  dmt_file <- file.path("microstates_statistics", paste0("dmt_", thiscond_file))
  harmine_file <- file.path("microstates_statistics", paste0("harmine_", thiscond_file))
  placebo_file <- file.path("microstates_statistics", paste0("placebo_", thiscond_file))
  thesefiles <- c(dmt_file, harmine_file, placebo_file)
  
  
  out_list <- lapply(thesefiles, readdat)
  subject_counts <- sapply(out_list, length)
  out <- do.call(cbind, out_list)
  
  Condition = as.factor(c(rep("DMT" , dim(out)[1]), rep("Harmine" , dim(out)[1]), rep("Placebo" , dim(out)[1])))
  Dat = as.numeric(as.vector(out))
  Subjects = as.factor(rep(1:dim(out)[1], dim(out)[2]))
  Data = data.frame(Dat, Condition, Subjects)
  
  model <- art(Dat ~ Condition + Error(Subjects), data = Data)
  a_out <- anova(model)
  
  return(data.frame(
    TestName = gsub("\\.txt$", "", thiscond_file),
    TestType = "Effect per map",
    df = a_out$Df[1],
    df.res = a_out$Df.res,
    F.value = a_out$`F value`[1],
    p.value = a_out$`Pr(>F)`[1]
  ))
}

# --- run_comp_syntax 
#  run non-parametric ANOVA for all syntax transitions

# - output 
# ~ data frame: formatted test results 
run_comp_syntax <- function(){
  dmt_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_1.mat"))$syntax
  harmine_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_2.mat"))$syntax
  placebo_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_3.mat"))$syntax
  syntax_results_list <- list()
  for(idx1 in 1:6){
    for(idx2 in 1:6){
      d = dmt_mat[ ,idx1 , idx2]; h = harmine_mat[ ,idx1 , idx2]; p = placebo_mat[ ,idx1 , idx2]
      Subjects = as.factor(rep(1:length(d), 3)); Condition = as.factor(c(rep("DMT", length(d)), rep("harmine", length(h)), rep("placebo", length(p))))
      data = c(d, h, p); Data = data.frame(data, Condition, Subjects)
      
      model <- art(data ~ Condition + Error(Subjects), data=Data)
      a_out <- anova(model)
      
      syntax_results_list[[length(syntax_results_list) + 1]] <- data.frame(
        TestName = paste0("M", idx1, "_to_M", idx2),
        TestType = "Syntax Transition",
        df = a_out$Df[1],
        df.res = a_out$Df.res,
        F.value = a_out$`F value`[1],
        p.value = a_out$`Pr(>F)`[1]
      )
    }
  }
  return(bind_rows(syntax_results_list))
}

# --- get_posthoc_results
# post-hoc tests 
# - input 
# significant_tests_df ~ data frame: significant results 
# - output 
# posthoc_results ~ data frame: post hoc results 

get_posthoc_results <- function(significant_tests_df) {
  if (nrow(significant_tests_df) == 0) return(NULL)
  
  posthoc_results <- purrr::map_dfr(1:nrow(significant_tests_df), function(i) {
    test_info <- significant_tests_df[i, ]
    test_name <- test_info$TestName
    test_type <- test_info$TestType
    
    if (test_type == "Main Effect") {
      pattern <- paste0("_", test_name, "\\.txt$")
      files_all <- list.files("microstates_statistics", full.names = TRUE)
      thesefiles <- files_all[grepl(pattern, files_all, ignore.case = TRUE)]
      out <- sapply(thesefiles, readdat)
      Condition = as.factor(c(rep("DMT" , dim(out)[1]), rep("harmine", dim(out)[1]), rep("placebo", dim(out)[1])))
      Dat = as.numeric(as.vector(out))
      Subjects = as.factor(rep(1:dim(out)[1], dim(out)[2]))
      Data = data.frame(Condition, Dat, Subjects)
      model <- art(Dat ~ Condition + Error(Subjects), data=Data)
      
    } else if (test_type == "Effect per map") { 
      thiscond_file <- paste0(test_name, ".txt")
      files <- file.path("microstates_statistics", paste0(c("dmt_", "harmine_", "placebo_"), thiscond_file))
      out_list <- lapply(files, readdat)
      out <- do.call(cbind, out_list)
      Condition = as.factor(rep(c("DMT", "harmine", "placebo"), each = nrow(out)))
      Dat = as.numeric(as.vector(out))
      Subjects = as.factor(rep(1:nrow(out), 3))
      Data = data.frame(Dat, Condition, Subjects)
      model <- art(Dat ~ Condition + Error(Subjects), data = Data)
      
    } else if (test_type == "Syntax Transition") {
      dmt_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_1.mat"))$syntax
      harmine_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_2.mat"))$syntax
      placebo_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_3.mat"))$syntax
      indices <- as.numeric(str_extract_all(test_name, "[0-9]+")[[1]])
      d = dmt_mat[ ,indices[1], indices[2]]; h = harmine_mat[ ,indices[1], indices[2]]; p = placebo_mat[ ,indices[1], indices[2]]
      data = c(d, h, p)
      Subjects = as.factor(rep(1:length(d), 3))
      Condition = as.factor(c(rep("DMT", length(d)), rep("harmine", length(h)), rep("placebo", length(p))))
      Data = data.frame(data, Condition, Subjects)
      model <- art(data ~ Condition + Error(Subjects), data=Data)
      
    } else { return(NULL) }
    
    # post-hoc test with Holm correction
    posthoc_df <- as.data.frame(art.con(model, "Condition", adjust="holm"))
    posthoc_df$TestName <- test_name 
    return(posthoc_df)
  })
  
  return(posthoc_results)
}

# plotting 

# --- read_gev
# reads GEV data 
read_gev <- function(){
  gev_file_path <- file.path('microstates_statistics', 'gev.txt')
  if (!file.exists(gev_file_path)) { warning("gev.txt not found."); return(NULL) }
  dat <- read.delim(gev_file_path, header = FALSE, sep = ',')
  dat <- dat %>% dplyr::rename(kvec = V1, gev = V2, kopt = V3) 
  p <- ggplot(as.data.frame(dat), aes(x=kvec, y=gev)) + geom_line(linewidth = 0.8, color = 'red') + labs(x="K", y = "GEV") + ylim(0.6, 0.9) + geom_hline(yintercept=dat$gev[dat$kopt == 1], linetype="dashed", color = "grey") + scale_x_continuous(breaks = seq(2, max(dat$kvec)), limits = c(2, max(dat$kvec))) + theme_classic() + theme(legend.position = "none")
  ggsave(file.path("microstates_figures", 'gev.pdf'), plot = p, device = 'pdf', height = 2, width = 2.5)
}

# -- mk_syntaxmap 
# creates a map for microstate syntax analysis 

# - input 
# conds ~ list: conditions 
# idx ~ int: index for conditions
mk_syntaxmap <- function(conds, idx){
  condnames <- list("DMT", "Harmine", "Placebo", "Difference"); m <- conds[[idx]]; df <- melt(m); colnames(df) <- c("x", "y", "P")
  if(idx < 4){ cp <- "Greens"; lo_lower <- 0; lo_upper <- 0.4 } else { cp <- "RdBu"; lo_upper <- 1; lo_lower <- -1 }
  p <- ggplot(df, aes(x = x, y = y, fill = P)) + geom_tile(color = "black") + scale_fill_gradientn(colors = hcl.colors(80, cp), trans='reverse', limits = c(lo_upper, lo_lower)) + coord_fixed() + scale_x_continuous(n.breaks = 6) + scale_y_continuous(n.breaks = 6) + theme_minimal() + ggtitle(condnames[[idx]]) + labs(y = "", x = "") + theme(axis.text.x = element_text(size = 15), axis.text.y = element_text(size = 15), plot.title = element_text(hjust = 0.5))
  if(!(idx == 3 || idx == 4)){ p <- p + theme(legend.position="none") }
  return(p)
}

# --- mkplot 
# creates violinplot 

# - input 
# Data ~ dataframe: microstate parameters 
# is_sig ~ boolean: is significant 
# posthoc_df ~ dataframe: post hoc results
mkplot <- function(Data, is_sig, posthoc_df = NULL){
  theme_set(theme_ggdist())
  yl <- case_when(
    any(Data$thiscond == "hurst") ~ "Hurst exponent",
    any(Data$thiscond == "mean_duration") ~ "ms",
    any(Data$thiscond == "complexity") ~ "Complexity index",
    any(Data$thiscond == "gfp_peaksfreq") ~ "Peaks per second",
    any(Data$thiscond == "markov") ~ "G1",
    TRUE ~ ""
  )
  ttl <- case_when(
    any(Data$thiscond == "hurst") ~ "Hurst",
    any(Data$thiscond == "mean_duration") ~ "Mean duration",
    any(Data$thiscond == "complexity") ~ "Complexity",
    any(Data$thiscond == "gfp_peaksfreq") ~ "GFP peaks per second",
    any(Data$thiscond == "markov") ~ "Markov",
    TRUE ~ ""
  )
  p <- ggplot(Data, aes(Condition, Dat, fill = Condition)) + 
    theme(legend.position="none", axis.title = element_text(size = 10)) + 
    labs(x = "", y = yl) + ggtitle(ttl) + 
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5)) + 
    ggdist::stat_halfeye(adjust = .5, width = .3, .width = 0, justification = -.3, point_colour = NA) + 
    geom_boxplot(width = .1, outlier.shape = NA) + 
    gghalves::geom_half_point(side = "l", range_scale = .4, alpha = .5, color = "black") + 
    scale_fill_manual(values=c("#D81B60", "#785EF0", "#648FFF")) + 
    scale_x_discrete(labels=c("DMT" = "DMT", "harmine" = "HAR", "placebo" = "PLA"))
  
  if(is_sig && !is.null(posthoc_df) && nrow(posthoc_df) > 0){
    sig_comparisons <- list()
    if ( (posthoc_df %>% filter(grepl("DMT - harmine", contrast, ignore.case=T)) %>% pull(p.value)) < 0.05) {
      sig_comparisons <- append(sig_comparisons, list(c("DMT", "harmine")))
    }
    if ( (posthoc_df %>% filter(grepl("DMT - placebo", contrast, ignore.case=T)) %>% pull(p.value)) < 0.05) {
      sig_comparisons <- append(sig_comparisons, list(c("DMT", "placebo")))
    }
    
    if(length(sig_comparisons) > 0) {
      y_positions <- max(Data$Dat, na.rm=TRUE) * (1.05 + (0:(length(sig_comparisons)-1) * 0.1))
      new_ylim_upper <- max(y_positions) * 1.15
      data_range <- max(Data$Dat, na.rm=TRUE) - min(Data$Dat, na.rm=TRUE)
      new_ylim_lower <- min(Data$Dat, na.rm=TRUE) - (0.05 * data_range)
      
      p <- p + 
        geom_signif(
          comparisons = sig_comparisons, 
          map_signif_level = TRUE, 
          annotation = "*", 
          y_position = y_positions
        ) +
        coord_cartesian(ylim = c(new_ylim_lower, new_ylim_upper), expand = FALSE, clip = "off")
    }
  }
  return(p)
}

# --- mkplot_single_map
# creates a plot for individual microstate maps 

# - input 
# thiscond_file ~ character: filename for condition 
# is_sig ~ boolean: is significant 
# posthoc_df ~ data frame: posthoc results 
mkplot_single_map <- function(thiscond_file, is_sig, posthoc_df = NULL){
  thiscond <- gsub("\\.txt$", "", thiscond_file); mapnumber = str_split(thiscond, '_')[[1]][2]; tc <- str_split(thiscond, '_')[[1]][1]
  files <- file.path("microstates_statistics", paste0(c("dmt_", "harmine_", "placebo_"), thiscond_file))
  out_list <- lapply(files, readdat)
  out <- do.call(cbind, out_list)
  Dat = as.numeric(as.vector(out))
  Condition = as.factor(rep(c("DMT", "harmine", "placebo"), each = nrow(out)))
  Data = data.frame(Condition, Dat)
  
  p <- ggplot(Data, aes(Condition, Dat, fill = Condition)) + 
    theme_classic() + theme(axis.title = element_text(size = 10)) + 
    ggdist::stat_halfeye(adjust = .5, width = .3, .width = 0, justification = -.3, point_colour = NA) + 
    geom_boxplot(width = .1, outlier.shape = NA) + 
    gghalves::geom_half_point(side = "l", range_scale = .4, alpha = .5, color = "black") + 
    scale_fill_manual(values=c("#D81B60", "#785EF0", "#648FFF")) + 
    scale_x_discrete(labels=c("DMT" = "DMT", "harmine" = "HAR", "placebo" = "PLA")) +
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5), legend.position="none")
  
  if(is_sig && !is.null(posthoc_df) && nrow(posthoc_df) > 0){
    sig_comparisons <- list()
    if ( (posthoc_df %>% filter(grepl("DMT - harmine", contrast, ignore.case=T)) %>% pull(p.value)) < 0.05) {
      sig_comparisons <- append(sig_comparisons, list(c("DMT", "harmine")))
    }
    if ( (posthoc_df %>% filter(grepl("DMT - placebo", contrast, ignore.case=T)) %>% pull(p.value)) < 0.05) {
      sig_comparisons <- append(sig_comparisons, list(c("DMT", "placebo")))
    }
    
    if(length(sig_comparisons) > 0) {
      y_positions <- max(Data$Dat, na.rm=TRUE) * (1.05 + (0:(length(sig_comparisons)-1) * 0.1))
      new_ylim_upper <- max(y_positions) * 1.15
      data_range <- max(Data$Dat, na.rm=TRUE) - min(Data$Dat, na.rm=TRUE)
      new_ylim_lower <- min(Data$Dat, na.rm=TRUE) - (0.05 * data_range)
      
      p <- p + 
        geom_signif(
          comparisons = sig_comparisons, 
          map_signif_level = TRUE, 
          annotation = "*", 
          y_position = y_positions
        ) +
        coord_cartesian(ylim = c(new_ylim_lower, new_ylim_upper), expand = FALSE, clip = "off")
    }
  }
  
  if(!(mapnumber == "1")){ p <- p + theme(axis.text.y=element_blank(), axis.ticks.y=element_blank()) + labs(y = "", x = "") } else { if(tc == 'occurrence'){ p <- p + labs(y = paste0(str_to_title(tc), "\n"), x = "") } else if (tc == 'coverage'){ p <- p + labs(y = paste0(str_to_title(tc), " (in %)"), x = "") } else if (tc == 'duration'){ p <- p + labs(y = paste0(str_to_title(tc), " (in s)"), x = "") } }
  if(tc == 'occurrence'){ p <- p + scale_y_continuous(labels=label_number(accuracy=1)) } else if (tc == 'duration'){ p <- p + scale_y_continuous(labels=label_number(accuracy=0.01)) } else if (tc == 'coverage'){ p <- p + scale_y_continuous(breaks=seq(0, 0.50, 0.1), labels=label_number(accuracy=0.01)) }
  
  if(tc %in% c("coverage", "duration")){ 
    p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank()) 
  }
  
  if(tc == "coverage"){ p <- p + ggtitle(paste0("M", mapnumber)) }
  
  return(p)
}

# --- mk_main_effect_plots
# plots main effects 

# - input 
# all_results ~ dataframe: all results for microstate parameter tests 
# all_posthoc_results: all posthoc results 
mk_main_effect_plots <- function(all_results, all_posthoc_results) {
  main_effect_tests <- c('hurst', 'mean_duration', 'markov', 'complexity', 'gfp_peaksfreq')
  plot_list <- purrr::map(main_effect_tests, function(test_name) {
    is_sig <- all_results %>% filter(TestName == test_name) %>% pull(is_significant)
    posthocs <- all_posthoc_results %>% filter(TestName == test_name)
    
    files = list.files("microstates_statistics", full.names = TRUE); thesefiles <- files[grepl(paste0('_', test_name), files)]; out <- sapply(thesefiles, readdat)
    Condition = as.factor(c(rep("DMT" , dim(out)[1]), rep("harmine", dim(out)[1]), rep("placebo", dim(out)[1]))); Dat = as.numeric(as.vector(out)); Subjects = as.factor(rep(1:dim(out)[1], dim(out)[2]))
    Data = data.frame(thiscond = test_name, Condition, Dat, Subjects)
    
    mkplot(Data, is_sig, posthocs)
  })
  g <- grid.arrange(grobs = plot_list, ncol = 3)
  ggsave(file=file.path("microstates_figures", "microstatestatistics_overview.pdf"), plot = g, width = 8.32, height = 6)
}

# --- mk_permap_plots
# make a plot for a specific map 

# - input 
# all_results ~ dataframe: all results for microstate parameter tests 
# all_posthoc_results: all posthoc results 
mk_permap_plots <- function(all_results, all_posthoc_results) {
  per_map_files <- paste0(unique(gsub("^(dmt|harmine|placebo)_", "", list.files("microstates_statistics", pattern = "occurrence_|duration_|coverage_"), ignore.case = TRUE)))
  
  plot_list <- purrr::map(per_map_files, function(test_file) {
    test_name <- gsub("\\.txt$", "", test_file)
    is_sig <- all_results %>% filter(TestName == test_name) %>% pull(is_significant)
    posthocs <- all_posthoc_results %>% filter(TestName == test_name)
    
    mkplot_single_map(test_file, is_sig, posthocs)
  })
  g <- grid.arrange(grobs = plot_list, ncol = 6)
  ggsave(file=file.path("microstates_figures", "microstatestatistics_permap.pdf"), plot = g, width = 9.5, height = 7)
}

# --- mk_syntax_plots
# creates plots for syntax analysis 

# - input 
# all_results ~ dataframe: all results for microstate parameter tests 
# all_posthoc_results: all posthoc results 
mk_syntax_plots <- function(all_results, all_posthoc_results) {
  dmt_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_1.mat"))$syntax
  harmine_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_2.mat"))$syntax
  placebo_mat = readMat(file.path("microstates_statistics", "coh_stats_syntax_3.mat"))$syntax
  
  res_dmt_corrected = matrix(0, 6, 6)
  
  significant_syntax_posthocs <- all_posthoc_results %>% 
    filter(TestName %in% (all_results %>% filter(TestType == "Syntax Transition", is_significant) %>% pull(TestName)))
  
  for(idx1 in 1:6){
    for(idx2 in 1:6){
      test_name <- paste0("M", idx1, "_to_M", idx2)
      posthocs <- significant_syntax_posthocs %>% filter(TestName == test_name)
      
      if(nrow(posthocs) > 0) {
        is_sig_dmt_har <- (posthocs %>% filter(grepl("DMT - harmine", contrast)) %>% pull(p.value)) < 0.05
        is_sig_dmt_pla <- (posthocs %>% filter(grepl("DMT - placebo", contrast)) %>% pull(p.value)) < 0.05
        is_sig_har_pla <- (posthocs %>% filter(grepl("harmine - placebo", contrast)) %>% pull(p.value)) < 0.05
        
        if(length(is_sig_dmt_har)==0) is_sig_dmt_har <- FALSE
        if(length(is_sig_dmt_pla)==0) is_sig_dmt_pla <- FALSE
        if(length(is_sig_har_pla)==0) is_sig_har_pla <- FALSE
        
        if (is_sig_dmt_har && is_sig_dmt_pla && !is_sig_har_pla) {
          dmt_har_est <- posthocs %>% filter(grepl("DMT - harmine", contrast)) %>% pull(estimate)
          dmt_pla_est <- posthocs %>% filter(grepl("DMT - placebo", contrast)) %>% pull(estimate)
          
          if(dmt_har_est > 0 && dmt_pla_est > 0) { res_dmt_corrected[idx1, idx2] <- 1 }
          else if(dmt_har_est < 0 && dmt_pla_est < 0) { res_dmt_corrected[idx1, idx2] <- -1 }
        }
      }
    }
  }
  
  dmt_mean <- apply(dmt_mat, 2:3, mean); harmine_mean <- apply(harmine_mat, 2:3, mean); placebo_mean <- apply(placebo_mat, 2:3, mean)
  plot_data_list <- list(dmt_mean, harmine_mean, placebo_mean, res_dmt_corrected)
  plist <- lapply(1:length(plot_data_list), function(idx) mk_syntaxmap(plot_data_list, idx))
  g <- grid.arrange(grobs=plist, ncol = 4, widths=c(1, 1, 1.35, 1.35))
  ggsave(file=file.path("microstates_figures", "microstatestatistics_syntax.pdf"), plot = g, width = 10, height = 3)
}


# --- mk_pval
# makes p-values text string 
# - input 
# pvals ~ double: pvalues 

# - output 
# ~ character: text with formatted p-value 
mk_pval <- function(pvals) {
  case_when(
    is.na(pvals) ~ "NA", 
    pvals < 0.001 ~ "< .001",
    TRUE ~ sub("0.", ".", format(round(pvals, 3), nsmall = 3), fixed = TRUE)
  )
}

# --- style_ft
# shared styling for all output tables
# - input
# ft ~ flextable
# - output
# ~ flextable
style_ft <- function(ft) {
  ft %>%
    theme_booktabs() %>%
    fontsize(size = 9, part = "all") %>%
    padding(padding.top = 1, padding.bottom = 1, part = "all") %>%
    line_spacing(space = 0.9, part = "all") %>%
    autofit()
}

# --- mk_anova_tables
# create ANOVA tables as editable Word tables
# - input
# all_results ~ data frame: all test results
mk_anova_tables <- function(all_results) {
  test_types <- unique(all_results$TestType)
  
  invisible(lapply(test_types, function(current_type) {
    table_data <- all_results %>% filter(TestType == current_type)
    matches <- str_match(table_data$TestName, "^([a-zA-Z]+)_(\\d+)$")
    
    formatted_data <- table_data %>%
      mutate(
        TestName_clean = case_when(
          TestName == "gfp_peaksfreq" ~ "GPF Peak Frequency",
          !is.na(matches[, 1]) ~ paste0(str_to_title(matches[, 2]), " M", matches[, 3]),
          TRUE ~ gsub(" To ", " to ", str_to_title(gsub("_", " ", TestName)))
        ),
        p_formatted = mk_pval(p.value),
        q_formatted = mk_pval(q.value),
        `df res` = round(df.res, 1),
        `F` = round(F.value, 2)
      )
    
    if (current_type == "Effect per map") {
      
      tbl <- formatted_data %>%
        separate(TestName_clean, into = c("Metric", "Map"), sep = " ", remove = FALSE) %>%
        arrange(Metric, Map) %>%
        dplyr::select(Metric, Map, df, `df res`, `F`,
                      "p-value" = p_formatted, "p-value (FDR)" = q_formatted,
                      is_significant)
      
      grouped <- as_grouped_data(tbl, groups = "Metric")
      sig_rows <- which(grouped$is_significant %in% TRUE)
      
      ft <- as_flextable(
        grouped,
        col_keys = setdiff(names(grouped), "is_significant")   
      )
      ft <- bold(ft, i = sig_rows, bold = TRUE)
      
    } else {
      
      tbl <- formatted_data %>%
        dplyr::select("Test Name" = TestName_clean, df, `df res`, `F`,
                      "p-value" = p_formatted, "p-value (FDR)" = q_formatted,
                      is_significant)
      
      ft <- flextable(
        tbl,
        col_keys = setdiff(names(tbl), "is_significant")
      )
      ft <- bold(ft, i = which(tbl$is_significant), bold = TRUE)
    }
    
    ft <- style_ft(ft)
    
    filename <- file.path("microstates_results",
                          paste0("microstates_res_", gsub(" ", "_", current_type), ".docx"))
    save_as_docx(ft, path = filename)
  }))
}

# --- mk_posthoc_tables 
# make posthoc tables as editable Word tables
# - input
# all_posthoc_data ~ dataframe: posthoc data
# significant_findings ~ dataframe: significant posthoc results
mk_posthoc_tables <- function(all_posthoc_data, significant_findings) {
  if (is.null(all_posthoc_data) || nrow(all_posthoc_data) == 0) {
    return(NULL)
  }
  
  significant_test_types <- unique(significant_findings$TestType)
  
  invisible(lapply(significant_test_types, function(current_type) {
    
    posthoc_data_subset <- all_posthoc_data %>%
      filter(TestName %in% (significant_findings %>%
                              filter(TestType == current_type) %>%
                              pull(TestName)))
    
    if (nrow(posthoc_data_subset) == 0) return(NULL)
    
    matches <- str_match(posthoc_data_subset$TestName, "^([a-zA-Z]+)_(\\d+)$")
    
    formatted_posthoc_data <- posthoc_data_subset %>%
      mutate(
        TestName_clean = case_when(
          TestName == "gfp_peaksfreq" ~ "GPF Peak Frequency",
          !is.na(matches[, 1]) ~ paste0(str_to_title(matches[, 2]), " (Map ", matches[, 3], ")"),
          TRUE ~ gsub(" To ", " to ", str_to_title(gsub("_", " ", TestName)))
        ),
        Metric = if_else(!is.na(matches[, 1]), str_to_title(matches[, 2]), NA_character_),
        MapNum = if_else(!is.na(matches[, 1]), as.numeric(matches[, 3]), NA_real_),
        p_formatted = mk_pval(p.value),
        `t-ratio` = round(t.ratio, 2),
        issig = p.value < 0.05,
        Comparison = contrast %>%
          str_replace_all(c(
            "harmine" = "HAR",
            "placebo" = "PLA",
            "DMT"     = "DMT/HAR"
          ))
      )
    
    if (current_type == "Effect per map") {
      
      posthoc_dat <- formatted_posthoc_data %>%
        arrange(Metric, MapNum) %>%
        mutate(MapLabel = paste0("M", MapNum)) %>%
        dplyr::select(Metric, "Map" = MapLabel, "Comparison", "t-ratio",
                      "Adj p-value" = p_formatted, issig)
      
      grouped <- as_grouped_data(posthoc_dat, groups = "Metric")
      
    } else {
      
      posthoc_dat <- formatted_posthoc_data %>%
        arrange(TestName_clean) %>%
        dplyr::select("Test" = TestName_clean, "Comparison", "t-ratio",
                      "Adj p-value" = p_formatted, issig)
      
      grouped <- as_grouped_data(posthoc_dat, groups = "Test")
    }
    
    sig_rows <- which(grouped$issig %in% TRUE)
    
    ft <- as_flextable(
      grouped,
      col_keys = setdiff(names(grouped), "issig")   
    )
    ft <- bold(ft, i = sig_rows, bold = TRUE)
    ft <- style_ft(ft)
    
    filename <- file.path("microstates_results",
                          paste0("microstates_res_posthoc_", gsub(" ", "_", current_type), ".docx"))
    save_as_docx(ft, path = filename)
  }))
}


if(!dir.exists("microstates_figures")){dir.create("microstates_figures")}
if(!dir.exists("microstates_results")){dir.create("microstates_results")}

# --- run_stats 
# runs all statistics
run_stats <- function(){
  main_effect_tests <- c('hurst', 'mean_duration', 'markov', 'complexity', 'gfp_peaksfreq')
  all_files <- list.files("microstates_statistics", pattern = "\\.txt$")
  param_files <- all_files[grepl("occurrence|duration|coverage", all_files)]
  param_files <- param_files[!grepl("mean", param_files)]
  per_map_tests <- unique(gsub("^(dmt|harmine|placebo)_", "", param_files, ignore.case = TRUE))
  main_results <- purrr::map_dfr(main_effect_tests, run_getstats)
  per_map_results <- purrr::map_dfr(per_map_tests, run_stats_pm)
  syntax_results <- run_comp_syntax()
  all_results <- bind_rows(main_results, per_map_results, syntax_results)
  
  # FDR-correction 
  all_results$q.value <- p.adjust(all_results$p.value, method = "BH")
  all_results$is_significant <- all_results$q.value < 0.05
  save(all_results, file = file.path("microstates_results", "microstates_param_res.R"))
  
  return(all_results)
}

# --- mk_figures
# makes all figures
mk_figures <- function(all_results, all_posthoc_results){
  read_gev()
  mk_main_effect_plots(all_results, all_posthoc_results)
  mk_permap_plots(all_results, all_posthoc_results)
  mk_syntax_plots(all_results, all_posthoc_results)
}

# --- mk_phtest
# post-hoc testing 
mk_phtest <- function(all_results){
  significant_findings <- all_results %>% filter(is_significant)
  ph_results <- get_posthoc_results(significant_findings)
  return(ph_results)
}


if(!dir.exists("microstates_figures")){dir.create("microstates_figures")}
if(!dir.exists("microstates_results")){dir.create("microstates_results")}

# # run ANOVAS 
# mk_statspm <- function(){
#   main_effect_tests <- c('hurst', 'mean_duration', 'markov', 'complexity', 'gfp_peaksfreq')
#   all_files <- list.files("microstates_statistics", pattern = "\\.txt$")
#   param_files <- all_files[grepl("occurrence|duration|coverage", all_files)]
#   param_files <- param_files[!grepl("mean", param_files)]
#   per_map_tests <- unique(gsub("^(dmt|harmine|placebo)_", "", param_files, ignore.case = TRUE))
#   main_results <- purrr::map_dfr(main_effect_tests, run_getstats)
#   per_map_results <- purrr::map_dfr(per_map_tests, run_stats_pm)
#   syntax_results <- run_comp_syntax()
#   all_results <- bind_rows(main_results, per_map_results, syntax_results)
#   return(all_results)
# }

# --- mk_posthoc_table
# make a posthoc results table 
# --- input
# all_results ~ data frame: all posthoc results
mk_posthoc_table <- function(all_results){
  significant_findings <- all_results %>% filter(is_significant)
  all_posthoc_results <- get_posthoc_results(significant_findings)
  mk_posthoc_tables(all_posthoc_results, significant_findings)
}

# run statistics
all_results <- run_stats()

# run posthoc tests
ph_results <- mk_phtest(all_results)

# make figures
mk_figures(all_results, ph_results)

# make tables
mk_anova_tables(all_results)
mk_posthoc_table(all_results)

# make figures per map
mk_figpm(all_results, ph_results)

# make ANOVA table
mk_anova_tables(all_results)

# make posthoc table
mk_posthoc_table(all_results)
