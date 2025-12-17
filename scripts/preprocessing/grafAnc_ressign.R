# This script takes the pop.txt file output from GrafAnc (see https://github.com/jimmy-penn/grafanc/blob/master/GrafAncDocumentation.md)
# and reassigns the poulation at continental level
# Note that the reassignment targets ambiguous samples for inclusion in AMR and may not be appropriate for all cohorts.

library(readr)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Please provide both input file path and output file path as command line arguments")
}

input_file <- args[1]
output_file <- args[2]

# Read the data file
grafanc_ancestry <- read_table(input_file)

# Function to assign ancestry groups based on population scores
ASSIGN_ANCESTRY <- function(ROW) {
  # Extract population scores using column names
  EA1 <- as.numeric(ROW["EA1"]) 
  EA2 <- as.numeric(ROW["EA2"])  
  EA4 <- as.numeric(ROW["EA4"])  
  AF1 <- as.numeric(ROW["AF1"])  
  AF2 <- as.numeric(ROW["AF2"])  
  AF3 <- as.numeric(ROW["AF3"])  
  EU1 <- as.numeric(ROW["EU1"])  
  EU2 <- as.numeric(ROW["EU2"]) 
  EU3 <- as.numeric(ROW["EU3"])  
  SA1 <- as.numeric(ROW["SA1"])  
  SA2 <- as.numeric(ROW["SA2"])  
  IC1 <- as.numeric(ROW["IC1"])  
  IC2 <- as.numeric(ROW["IC2"])  
  IC3 <- as.numeric(ROW["IC3"])  
  FPCT <- as.numeric(ROW["Pf"])
  APCT <- as.numeric(ROW["Pa"])
  GD1 <- as.numeric(ROW["GD1"])
  GD3 <- as.numeric(ROW["GD3"])
  
  ANCID <- 0
  
  # South Asia
  if (IC1 > 0.5 && FPCT < 15) {
    if (SA2 < -0.1) {
      ANCID <- 402  # Gujarati
    } else if (SA2 > 0.7) {
      ANCID <- 403  # Pakistan
    } else if (SA1 < -0.6) {
      ANCID <- 404  # Sri Lanka
    } else if (SA1 > 0.1) {
      ANCID <- 405  # Bangladesh
    } else {
      ANCID <- 401  # India
    }
  }
  # East Asia
  else if (IC1 > -0.3 && APCT > 40) {
    if (EA2 > 1.4) {
      ANCID <- 501  # Ryukyu
    } else if (EA2 > 0.4) {
      ANCID <- 502  # Japan
    } else if (EA4 > -0.7 && EA4 < -0.2 && EA1 < -0.3) {
      if (EA4 < -0.48) {
        ANCID <- 506  # Northern China 2 (Daur, Xibo, Hezhe)
      } else {
        ANCID <- 508  # Southern China 2 (Naxi, Tu, Yi)
      }
    } else if (EA2 > -0.3 && EA1 < -0.3) {
      ANCID <- 503  # Korea
    } else if (EA4 > -0.2 && EA4 > EA1 + 0.1) {
      ANCID <- 504  # Northern Asian
    } else if (EA1 < -0.6) {
      ANCID <- 505  # Northern China 1
    } else if (EA1 < -0.1) {
      ANCID <- 507  # Southern China 1
    } else if (EA1 < 0.5) {
      ANCID <- 509  # Southeast Asian
    } else if (EA2 > -1) {
      ANCID <- 510  # Thailand
    } else {
      ANCID <- 511  # Other East Asia
    }
  }
  # Europe and part of MENA
  else if (EU1 < 1.6 && IC2 < -0.25) {
    if (IC3 < 3.5 - 3.1 * EU1) {
      # Europe
      if (IC3 > -0.3) {
        ANCID <- 308  # Other Europe
      } else if (EU2 > 0.3) {
        ANCID <- 301  # Finland
      } else if (EU3 > -0.4 - EU1) {
        if (EU3 > EU1 + 1.1) {
          ANCID <- 305  # Northeast Europe
        } else if (EU3 < 1.3 * EU1 - 1.3) {
          ANCID <- 307  # Balkans
        } else {
          ANCID <- 306  # Southeast Europe
        }
      } else {
        if (EU3 < EU1 - 1.0) {
          ANCID <- 304  # South Europe
        } else if (EU2 > -0.75 && EU1 < -0.75) {
          ANCID <- 302  # North Europe
        } else {
          ANCID <- 303  # West Europe
        }
      }
    } else {
      # MENA
      if (IC3 > 0.3) {
        ANCID <- 203  # Middle East 1
      } else {
        ANCID <- 202  # Middle East 2
      }
    }
  }
  # North Africa and Middle East
  else if (EU1 > 1.6 && IC2 < 0.4) {
    if (IC3 < -0.3) {
      ANCID <- 201  # North Africa
    } else {
      ANCID <- 202  # Middle East 2
    }
  }
  # Northeast Africa
  else if (EU1 > 2.2 && IC2 < 1.4) {
    ANCID <- 106  # Northeast Africa
  }
  # Latin American 1
  else if (GD1 > 1.4758) {
    if (IC1 < -0.2) {
      if (GD3 > 0.05) {
        ANCID <- 603  # Native American
      } else {
        ANCID <- 602  # Other Latin American
      }
    } else {
      ANCID <- 308  # Other Europe
    }
  }
  # Black background
  else {
    if (IC1 < 0.9 * GD1 - 1.28) {
      ANCID <- 601  # Latin American 1
    } else {
      # West Africa
      if (AF3 < AF1 * 4.0 / 3 + 0.4) {
        if (AF3 > 0.5) {
          ANCID <- 108  # Other Africa
        } else {
          if (AF1 > 0.6) {
            if (AF3 > -0.1) {
              ANCID <- 104  # Kenya
            } else {
              ANCID <- 105  # Southern Africa
            }
          } else {
            ANCID <- 103  # Central Africa
          }
        }
      } else {
        if (AF1 > -0.8 && AF2 > -0.6 && AF2 < 0.9 * AF1 + 0.8) {
          ANCID <- 107  # African American
        } else {
          if (AF3 > 0.5) {
            ANCID <- 108  # Other Africa
          } else if (AF2 < -0.1) {
            ANCID <- 101  # Nigeria
          } else {
            ANCID <- 102  # West Africa
          }
        }
      }
    }
  }
  
  return(ANCID)
}

# Create the pop_map dataframe
pop_map <- data.frame(
  Anc_popID = c(100, 200, 300, 400, 500, 600, 700, 800),
  New_Pop = c("AFR", "MEN", "EUR", "SAS", "EAS", "AMR", "OCN", "MIX")
)


grafanc_ancestry_newAnc <- grafanc_ancestry %>% 
  mutate(NEW_ANCESTRY_ID = apply(., 1, ASSIGN_ANCESTRY)) %>%
  mutate(New_Anc_pop = floor(NEW_ANCESTRY_ID / 100) * 100) %>%
  inner_join(pop_map, by = c("New_Anc_pop"="Anc_popID")) 

# Write the results to a CSV file
write.csv(grafanc_ancestry_newAnc, file = output_file, row.names = FALSE, quote = FALSE) 
