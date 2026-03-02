
library(tidyverse)

# --- get_condorder
# extract condition order per person 

# - input 
# partid ~ character: participant id 

# - output 
# out ~ character: condition order (formatted)
get_condorder <- function(partid){
  t <- dat %>% filter(studid == partid)
  condorder <- unique(t$drug)
  
  out <- paste(condorder, collapse = " -> ")
  return(out)
}

# get participant mean/sd age 
dat <- read.csv("acute_change_bl.csv")

participants <- c("1001", "1002", "1003", "1004", "1006", "1009", "1010", "1011", "1013", "1014", "1016", 
                  "1019", "1021", "1022", "1023", "1024", "1025", "1026", "1027", "1028", "1029", "1031", "1038", "1040", 
                  "1041")


sequences <- sapply(participants, function(x)get_condorder(x))

chisq.test(table(sequences))

demodat <- read.csv("disemb_demo.csv")

out <- demodat %>% 
  filter(studid %in% participants) 

m <- mean(out$demo_age)
sd <- round(sd(out$demo_age), 2)

