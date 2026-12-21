# Regenerate Supplementary Table S3 of PMC13512344 (Genes 2026, 17(8): 848) in base R and
# compare every cell with the transcription in table_s3_docking.csv.
# Run:  Rscript replay.R     (exits non-zero on any mismatch)

pub <- read.csv("table_s3_docking.csv", colClasses = "character")

set.seed(123)

proteins <- c("NFYA", "SLC25A5", "CUL7", "GPC1", "GUCA2B", "WWTR1", "WAS", "DSG2",
              "TMEM98", "TNFRSF17", "CROT", "ABCA7", "MYLIP", "LAP3", "CYP51A1", "CTNNA1")
drugs <- c("Mitoxantrone", "Oxaliplatin", "Obatoclax_Mesylate", "Dactinomycin", "Sapitinib",
           "JQ1", "Luminespib", "KU-55933", "PF-4708671", "Paclitaxel")
baseline <- c(NFYA = -5.5, SLC25A5 = -6.5, CUL7 = -6, GPC1 = -6.5, GUCA2B = -6,
              WWTR1 = -5.5, WAS = -6, DSG2 = -6.5, TMEM98 = -6.5, TNFRSF17 = -6.5,
              CROT = -7.5, ABCA7 = -6.5, MYLIP = -6, LAP3 = -7.5, CYP51A1 = -7.5, CTNNA1 = -6)

Protein <- rep(proteins, times = 10)
Drug <- rep(drugs, each = 16)
shift <- rep(0, 160)
shift[Drug %in% c("Sapitinib", "PF-4708671") & Protein %in% c("CUL7", "WWTR1", "MYLIP")] <- -2
shift[Drug == "Paclitaxel" & Protein %in% c("WAS", "CTNNA1")] <- -1.5

aff_gen <- rnorm(160, mean = baseline[Protein] + shift, sd = 0.5)   # uniform draws 0-319
rmsd_gen <- runif(160, min = 0.5, max = 3)                          # uniform draws 320-479
Affinity <- round(aff_gen, 2)
bs_gen <- ifelse(Affinity <= -7, "Strong", ifelse(Affinity > -5, "Weak", "Moderate"))

# half the rounding step of each printed number
half_step <- function(txt) {
  dec <- ifelse(grepl("\\.", txt), nchar(sub("^[^.]*\\.", "", txt)), 0)
  0.5 * 10^(-dec)
}

n_grid <- sum(pub$Protein == Protein & pub$Drug == Drug)
n_aff <- sum(abs(as.numeric(pub$Affinity) - aff_gen) <= 0.005 + 1e-12)   # 2-decimal column
n_rmsd <- sum(abs(as.numeric(pub$RMSD) - rmsd_gen) <= half_step(pub$RMSD))
n_r15 <- sum(as.numeric(pub$RMSD) == as.numeric(formatC(rmsd_gen, digits = 15, format = "g")))
n_bs <- sum(pub$Binding_Strength == bs_gen)

cat(sprintf("Protein x Drug order: %d of 160 rows\n", n_grid))
cat(sprintf("Affinity: %d of 160 reproduced\n", n_aff))
cat(sprintf("RMSD: %d of 160 reproduced (%d equal the generated value printed to 15 significant digits)\n", n_rmsd, n_r15))
cat(sprintf("Binding_Strength: %d of 160 reproduced\n", n_bs))
ok <- n_aff + n_rmsd + n_bs
cat(sprintf("\n%d of 480 Table S3 cells reproduced in R at their printed precision.\n", ok))
quit(status = if (ok == 480 && n_grid == 160) 0 else 1)
