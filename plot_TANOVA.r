library(lattice)
library(magick)
library(tidyverse)
library(lme4)
library(emmeans)
library(insight)
library(dplyr)
library(broom.mixed)  
library(gt)         
library(R.matlab)
library(kableExtra)
library(stringr)

# make levelplots
dat <- read.csv(file.path("microstates_TANOVA", "microstates_TANOVA.csv"))
dat$issig <- dat$p_corrected < 0.05
diss_matrix <- matrix(dat$DISS, nrow = 6, ncol = 3)
sig_matrix <- matrix(dat$issig, nrow = 6, ncol = 3)

rownames(diss_matrix) <- paste0( rep("M",dim(diss_matrix)[1]) , c(1:dim(diss_matrix)[1]))
colnames(diss_matrix) <- c("DMT/HAR vs PLA", "DMT/HAR vs HAR", "PLA vs HAR")

diss_matrix_flipped <- diss_matrix[, ncol(diss_matrix):1]
sig_matrix_flipped <- sig_matrix[, ncol(sig_matrix):1]

trellis.par.set(fontsize = list(text = 12))
lplot <- levelplot(diss_matrix_flipped, 
                   colorkey = list(
                     space = "bottom",
                     title = list("DISS", cex = 1, font = 2)
                   ),
                   xlab = "", 
                   ylab = "",
                   panel = function(x, y, z, ...) {
                     panel.levelplot(x, y, z, ...) 
            
                     is_sig_vector <- as.vector(sig_matrix_flipped)
 
                     sub <- list(...)$subscripts
                     sn <- sig_matrix_flipped[sub]
                     
                     ltext(x[sn], y[sn], labels = "*", cex = 2, col = "black")
                   })

# read TANOVA topographies 
topofiles <- list.files(file.path("microstates_TANOVA","microstates_plots"), pattern = "diffmap", full.name = TRUE)

# --- prepimg 
# reads and trims pdf with topography 

# - input 
# fname ~ character: filename 

# - output 
# outimg ~ image magick: topography 
prepimg <- function(fname){
  imgfile <- image_read_pdf(fname)
  
  outimg <- imgfile %>% 
    image_trim()
  
  return(outimg)
}

imgs <- sapply(topofiles, prepimg)

# diffmap__1 == DMT-HAR 
# diffmap__2 == DMT-PLA
# diffmap__3 == HAR-PLA

# 1 HAR-PLA, 2 DMT-HAR, 3 DMT-PLA
topo <- image_append(c(imgs[[3]], imgs[[1]], imgs[[2]]))


# create table for TANOVA results 
replacements <- c("DMT" = "DMT/HAR", "harmine" = "HAR", "placebo" = "PLA")

paper_table_data <- dat %>%
  mutate(
    Comparison = str_replace_all(Comparison, replacements),
    across(starts_with("p_"), ~ format_p(round(.x, 3), name = NULL)),
    DISS = round(DISS, 2)
  ) %>%
  select(
    Comparison, 
    Microstate, 
    DISS,
    `p-value` = p_uncorrected,
    `p-value (FDR)` = p_corrected
  )

group_counts <- table(paper_table_data$Comparison)

paper_table <- paper_table_data %>%
  select(-Comparison) %>%
  kbl(
    format = "latex", 
    booktabs = TRUE, 
    escape = FALSE, 
    align = "lcccc"
  ) %>%
  pack_rows(index = group_counts) %>% 
  save_kable(file = "microstates_paper_figures/TANOVA_table.pdf")

