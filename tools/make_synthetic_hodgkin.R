# Build a synthetic Hodgkin lymphoma cohort with the same columns as the 2021 KHCC teaching CSV.
# No real row is copied: each patient is simulated from marginal distributions,
# with stage-dependent event/death hazards estimated from the real file.
# Usage: Rscript tools/make_synthetic_hodgkin.R <real_csv> <out_csv>
args <- commandArgs(TRUE); real <- read.csv(args[1]); set.seed(2027); n <- 300
d <- function(x) as.Date(x, "%m/%d/%Y")
real$dx <- d(real$DateOfDiagosis); real$ev <- d(real$dateOfEvent); real$dd <- d(real$dateOfDeath)
smp <- function(x, n) sample(x[!is.na(x) & x != ""], n, TRUE)
stage <- smp(real$Stage, n)
age <- round(pmin(pmax(smp(real$patage, n) + rnorm(n, 0, 1.2), 2), 18), 1)
gender <- smp(real$Gender, n)
weight <- round(pmax(10, 2.2 * age + 9 + rnorm(n, 0, 6)), 1)
risk <- ifelse(stage %in% c("I", "II") & runif(n) < .75, "LR", ifelse(stage == "IV" | runif(n) < .5, "HR", "IR"))
regimen <- smp(real$Regimen, n); cycles <- smp(real$Total_cycles, n)
cr_after <- pmin(cycles, smp(real$CR_After_cycles, n))
# stage-specific monthly hazards from the real file (events / person-months)
fu <- as.numeric(real$ev - real$dx) / 30.44
rate <- function(evcol) tapply(seq_len(nrow(real)), real$Stage, function(i) sum(evcol[i], na.rm=TRUE) / sum(fu[i], na.rm=TRUE))
h_ev <- rate(real$Event); h_dd <- rate(real$Died)
dx <- as.Date("2005-01-01") + sample(0:(365*12), n, TRUE)
cens <- runif(n, 12, 150)                          # months of follow-up
mult <- c(I = 0.6, II = 0.8, III = 1.6, IV = 2.6)[sub("S$", "", trimws(stage))]  # sharpen the stage gradient for teaching
t_ev <- rexp(n, h_ev[stage] * mult); t_dd <- t_ev + rexp(n, pmax(h_dd[stage] / pmax(mean(real$Event, na.rm=TRUE), .05), 1e-4))
event <- as.integer(t_ev < cens); died <- as.integer(t_dd < cens)
t1 <- pmin(t_ev, cens); t2 <- pmin(t_dd, cens)
out <- data.frame(
  patage = age, Gender = gender, weight = weight,
  DateOfDiagosis = format(dx, "%m/%d/%Y"), CR_After_cycles = cr_after,
  Chemotherapy = paste(cycles, regimen), Regimen = regimen, Total_cycles = cycles,
  Histology = smp(real$Histology, n), BMT = rbinom(n, 1, mean(real$BMT, na.rm=TRUE)),
  Radiation = rbinom(n, 1, mean(real$Radiation, na.rm=TRUE)), RiskGroup = risk, Stage = stage,
  Bsymptoms = rbinom(n, 1, mean(real$Bsymptoms, na.rm=TRUE)), Bulky = rbinom(n, 1, mean(real$Bulky, na.rm=TRUE)),
  Nationality = smp(real$Nationality, n),
  Outcome = ifelse(died == 1, "Dead", ifelse(event == 1, "Alive after relapse", "Alive in CR")),
  Event = event, dateOfEvent = format(dx + round(t1 * 30.44), "%m/%d/%Y"),
  Died = died, dateOfDeath = format(dx + round(t2 * 30.44), "%m/%d/%Y"))
write.csv(out, args[2], row.names = FALSE)
cat("rows:", nrow(out), " events:", sum(event), " deaths:", sum(died), "\n")
print(table(out$Stage, out$Event))
