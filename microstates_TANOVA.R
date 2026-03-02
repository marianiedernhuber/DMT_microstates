
library(knitr)
library(kableExtra)
library(dplyr)
library(scales)

# read tanova data 
dat <- read.csv(file.path("microstates_TANOVA", "microstates_TANOVA.csv"))

# fdr-corrected dtaa
dat$q_fdr_corrected <- p.adjust(dat$p_uncorrected, method = "BH")

# make table 
kable_obj <- dat %>%
  mutate(
    is_significant = q_fdr_corrected < 0.05,
    
    DISS_formatted = as.character(round(DISS, 3)),
    p_uncorrected_formatted = pvalue(p_uncorrected, accuracy = 0.001, add_p = FALSE),
    q_fdr_corrected_formatted = pvalue(q_fdr_corrected, accuracy = 0.001, add_p = FALSE),
    
    Microstate = ifelse(is_significant, paste0("\\textbf{", Microstate, "}"), Microstate),
    DISS = ifelse(is_significant, paste0("\\textbf{", DISS_formatted, "}"), DISS_formatted),
    p_uncorrected = ifelse(is_significant, paste0("\\textbf{", p_uncorrected_formatted, "}"), p_uncorrected_formatted),
    q_fdr_corrected = ifelse(is_significant, paste0("\\textbf{", q_fdr_corrected_formatted, "}"), q_fdr_corrected_formatted)
  ) %>%
  select(Comparison,
         " " = Microstate,
         "DISS" = DISS,
         "p" = p_uncorrected,
         "p (FDR)" = q_fdr_corrected
  ) %>%
  kbl(escape = FALSE, 
      align = "c",
      format = "latex",
      booktabs = TRUE) %>%
  pack_rows(index = c("DMT vs Placebo" = 6, "DMT vs Harmine" = 6, "Placebo vs Harmine" = 6))

# save kable table 
save_kable(kable_obj, file = file.path("microstates_results", "TANOVA_results.pdf"))
