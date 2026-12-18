# ---
# title: Clean bird detections and compute community metrics
# author: Brendan Casey
# created: 2023-02-09 (as 1_birdData.Rmd); converted 2026-12-18
# inputs:
#   - 0_data/external/BAM_ss_spp.csv (BAM point counts)
#   - 0_data/external/wildtrax/wildtrax_raw_2023-02-09.rData
#     (WildTrax ARU summary reports, downloaded 2023-02-09)
#   - 0_data/external/IBP-Alpha-Codes20.csv (species codes)
#   - traitdata::elton_birds (EltonTraits 1.0, R package data)
# outputs:
#   - 0_data/processed/bird/bd_community.rData (one row per
#     station x survey year: effort, taxonomic and functional
#     diversity)
#   - 0_data/processed/spatial/bird/ss_xy.rData and ss_xy.shp
#     (station x survey year locations, WGS 84)
# notes:
#   Combines BAM point counts and WildTrax ARU detections, removes
#   non-bird, unidentified, rare (<= 5 detections) and flyover
#   species, and computes richness, Shannon and other diversity
#   indices plus FD::dbFD functional indices per station-year.
#   - Converted from the notebook 1_birdData.Rmd (archived) with
#     the same statements in the same order. Only the code that
#     produced the files used downstream is kept; the dated
#     save-then-reload steps were replaced by stable file names.
#   - Several steps select columns by position (e.g. bd_wide[-c(1:9)])
#     and so depend on the column order built above them. Do not
#     reorder columns without checking these.
#   - The WildTrax download is off by default (download_wildtrax).
#     WildTrax data change over time, so the 2023-02-09 snapshot is
#     the raw input of record. To download again, set
#     WT_USERNAME and WT_PASSWORD in .Renviron (never commit them).
#     The wildRtrax API has changed since 2023; the download call
#     is kept as it was run and may need updating.
#   - R >= 4.5 renamed aggregate()'s `formula` argument to `x`, so
#     the formula is now passed by position (same computation).
#   - Checked 2026-12-18 (R 4.5.0, Windows): run from the
#     2023-02-09 snapshot, bd_community and ss_xy equal the files of
#     record in every value and in row order, but are not
#     bit-identical. shan, hill, FRic, FDiv and FDis differ by
#     < 1e-13 (floating-point noise from vegan and FD on a different
#     platform), and dplyr >= 1.1 orders the internal grouping
#     attribute in the C locale. Section 8 therefore keeps the files
#     of record when a rebuild is equivalent within
#     reference_tolerance, and stops on any larger difference.
# ---

# 1. Setup ----

## 1.1 Load packages ----
library(tidyverse) # data manipulation (version: 2.0.0)
library(lubridate) # dates (version: 1.9.4)
library(expss) # mean_col_if() for TMTT counts (version: 0.11.7)
library(traitdata) # elton_birds trait table (version: 0.0.1)
library(fuzzyjoin) # fuzzy species-name joins (version: 0.1.6)
library(vegan) # diversity indices (version: 2.7-1)
library(FD) # functional diversity, dbFD() (version: 1.0-12.6)
library(sf) # station locations (version: 1.1.2)

## 1.2 String collation ----
# Sort strings with ICU (en_US) so factor levels and aggregate()
# groups follow the order of the original macOS run on any OS
# (Windows' default collation puts ":" before "_"). Row order
# matters: the bootstrap draws harvest areas in order of first
# appearance.
icuSetCollate(locale = "en_US")

## 1.3 Paths and run controls ----
bam_file <- "0_data/external/BAM_ss_spp.csv"
alpha_file <- "0_data/external/IBP-Alpha-Codes20.csv"
wildtrax_file <- paste0(
  "0_data/external/wildtrax/",
  "wildtrax_raw_2023-02-09.rData"
)
out_bird_dir <- "0_data/processed/bird"
out_xy_dir <- "0_data/processed/spatial/bird"
ref_community <- "0_data/reference/bird/bd_community_2023-03-20.rData"
ref_xy <- "0_data/reference/bird/ss_xy_2023-02-10.rData"

# FALSE stops before saving if a result differs from its file of
# record (see notes); TRUE saves it anyway, with a warning.
accept_reference_mismatch <- FALSE
# Differences below this are floating-point noise (see notes).
reference_tolerance <- 1e-10

source("1_code/r/utils/check_against_reference.R")

# TRUE downloads the WildTrax projects again (see notes) and saves
# a new dated snapshot; FALSE uses the 2023-02-09 snapshot.
download_wildtrax <- FALSE
# WildTrax project ids used in the study.
wildtrax_projects <- c(
  "381", "31", "161", "41", "73", "334", "600", "620", "592",
  "85", "10", "5", "1360", "1115", "80", "81", "82", "83",
  "361", "1360", "1115", "1884"
)

dir.create(out_bird_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_xy_dir, showWarnings = FALSE, recursive = TRUE)

# 2. BAM data ----
# Point counts from the Boreal Avian Modelling Project. Duplicate
# station records are summed and durations converted to seconds.
BAM <- read.csv(bam_file, header = TRUE)
b <- BAM %>%
  filter(DATE != "")

# Rename coordinate columns, tag the source, drop column 2.
names(b)[7] <- "x"
names(b)[8] <- "y"
b$source <- "BAM"
b <- b[-c(2)]

# Myrtle warbler is recorded as yellow-rumped warbler.
b$SPECIES[b$SPECIES == "MYWA"] <- "YRWA"

# Sum abundance over duplicate station records; `.` is every
# column not named as a grouping variable.
b <- aggregate(
  . ~ SS + DATE + TIME + MAXDUR + MAXDIS + x + y + surveyType +
    SPECIES + source,
  b, sum
)
b$DATE <- as.Date(b$DATE)
b$MAXDUR <- b$MAXDUR * 60 # minutes to seconds

# 3. WildTrax data ----

## 3.1 Download or load the raw reports ----
if (download_wildtrax) {
  wildRtrax::wt_auth()
  projects <- wildRtrax::wt_get_download_summary(sensor_id = "ARU")
  projects.test <- projects %>%
    filter(project_id %in% wildtrax_projects)
  dat.list <- list()
  error.log <- data.frame()
  for (i in 1:nrow(projects.test)) {
    dat.list[[i]] <- try(wildRtrax::wt_download_report(
      project_id = projects.test$project_id[i],
      sensor_id = projects.test$sensorId[i],
      weather_cols = F, report = "summary"
    ))
    print(paste0(
      "Finished dataset ", projects.test$project[i], " : ", i,
      " of ", nrow(projects.test), " projects"
    ))
  }
  dat <- do.call(rbind, dat.list)
  wildtrax_file <- file.path(
    dirname(wildtrax_file),
    paste0("wildtrax_raw_", Sys.Date(), ".rData")
  )
  save(dat, projects.test, error.log, file = wildtrax_file)
} else {
  load(wildtrax_file) # dat, projects.test, error.log
}

## 3.2 Format detections ----
# Transcribed recordings only, renamed to match the BAM columns.
w <- dat %>%
  filter(status == "Transcribed") %>%
  dplyr::rename(c(
    SS = location, x = longitude, y = latitude,
    SPECIES = species_code, ABUND = abundance
  )) %>%
  mutate(source = "WT") %>%
  mutate(surveyType = "ARU") %>%
  mutate(MAXDIS = "Inf") %>%
  mutate(MAXDIS = as.numeric(MAXDIS)) %>%
  mutate(recording_date = lubridate::as_datetime(recording_date)) %>%
  mutate(DATE = lubridate::date(recording_date)) %>%
  mutate(TIME = format(as.POSIXct(recording_date), format = "%H:%M"))

w$SPECIES[w$SPECIES == "MYWA"] <- "YRWA"

# Survey duration in seconds, from method strings such as "180s".
w$MAXDUR <- as.numeric(gsub("s.*$", "", w$method))

w <- w %>%
  dplyr::select(c(
    "SS", "DATE", "TIME", "MAXDUR", "MAXDIS", "x", "y",
    "surveyType", "SPECIES", "ABUND", "source",
    "individual_appearance_order"
  )) %>%
  filter(ABUND != "N/A" & !grepl("CI", ABUND) & ABUND != "")

## 3.3 Separate numeric and too-many-to-count abundances ----
w2 <- w
w2$ABUND_TMTT[w2$ABUND == "TMTT"] <- "TMTT"

w_TMTT <- filter(w2, w$ABUND == "TMTT")
w_TMTT <- distinct(w_TMTT)

# One row per detected individual, numeric abundance only.
w_ABUND <- filter(w2, w2$ABUND != "TMTT")
w_ABUND <- distinct(w_ABUND) %>%
  mutate(ABUND = as.numeric(ABUND))

# Total abundance per species and station visit.
w_ABUND <- stats::aggregate(
  ABUND ~ SS + DATE + TIME + MAXDUR + MAXDIS + x + y +
    surveyType + SPECIES + source,
  data = w_ABUND, FUN = sum
)

## 3.4 Estimate TMTT abundances ----
# For each species, TMTT ("too many to count") is replaced by the
# mean size of its groups larger than 3 (from BAM and numeric
# WildTrax counts), or by 4 if it was never counted in such groups.
bd <- dplyr::bind_rows(b, w_ABUND)
bd_wide <- tidyr::spread(bd, SPECIES, ABUND, fill = 0)

bx <- bd_wide[-c(1:9)] # species columns
bmean <- round(mean_col_if(gt(3), bx), digits = 0)
bm <- as.data.frame(bmean)
bm <- cbind(rownames(bm), data.frame(bm, row.names = NULL))
colnames(bm) <- c("SPECIES", "ABUND_TMTT_2")
bm[is.na(bm)] <- 4

w_TMTT <- left_join(w_TMTT, bm)
w_TMTT <- w_TMTT %>%
  mutate(ABUND = (ABUND_TMTT_2)) %>%
  dplyr::select(-c(ABUND_TMTT))

## 3.5 Recombine WildTrax detections ----
w_f <- w %>%
  filter(ABUND != "TMTT") %>%
  mutate(ABUND = as.numeric(ABUND)) %>%
  bind_rows(w_TMTT) %>%
  dplyr::select(-c(ABUND_TMTT_2)) %>%
  distinct()

# Re-sum so abundances include the TMTT estimates.
w_f <- aggregate(
  ABUND ~ SS + DATE + TIME + MAXDUR + MAXDIS + x + y +
    surveyType + SPECIES + source,
  data = w_f, FUN = sum
)

# 4. Combine and filter species ----

## 4.1 Combine BAM and WildTrax ----
bd_a <- bind_rows(b, w_f)
bd_a <- bd_a[c(
  "SS", "x", "y", "DATE", "TIME", "MAXDUR", "MAXDIS",
  "surveyType", "source", "SPECIES", "ABUND"
)]

## 4.2 Species list with names ----
# Drop non-bird and unidentified codes by matching to the IBP
# alpha codes; two codes in the data are outdated.
bird_alpha <- read.csv(alpha_file)
spp <- as.data.frame(unique(bd_a$SPECIES)) %>%
  dplyr::rename("SPEC" = "unique(bd_a$SPECIES)")
spp$SPEC[spp$SPEC == "STSP"] <- "NESP"
spp$SPEC[spp$SPEC == "GRAJ"] <- "CAJA"

bn <- inner_join(spp, bird_alpha, by = "SPEC") %>%
  separate(SCINAME,
    into = c("Genus", "Species"),
    sep = " (?=[^ ]+$)"
  )
bn_1 <- bn %>%
  filter(!grepl("Unidentified", COMMONNAME))

## 4.3 Detection threshold ----
# Total detections (station visits with the species) per species;
# keep species detected more than 5 times.
bd_wide <- spread(bd_a, SPECIES, ABUND, fill = 0)
b <- bd_wide[-c(1:9)]
totDet <- colSums(b != 0)
totDet <- totDet[order(-totDet)]
totDet <- as.data.frame(totDet)
ba <- bird_alpha[c(2, 4)]
totDet <- left_join(
  rownames_to_column(totDet, "SPEC"), ba,
  by = c("SPEC" = "SPEC")
)
totDet <- totDet[c(1, 3, 2)]
names(totDet)[1] <- "spp"

totDet_f <- totDet %>%
  filter(totDet > 5)
bn_2 <- semi_join(bn_1, totDet_f, by = c("SPEC" = "spp"))

## 4.4 Match EltonTraits and drop flyover families ----
# Species match EltonTraits by scientific or common name (edit
# distance <= 1); waterfowl, pelicans, loons and grebes are
# removed as flyovers.
el <- elton_birds
bn_3 <- stringdist_semi_join(bn_2, el,
  by = c("Genus", "Species"), max_dist = 1, ignore_case = TRUE
)
bn_4 <- stringdist_semi_join(bn_2, el,
  by = c("COMMONNAME" = "English"), max_dist = 1, ignore_case = TRUE
)
bn_5 <- rbind(bn_3, bn_4) %>%
  distinct()

bn_7 <- bn_5 %>%
  left_join(el) %>%
  filter(Family != "Anatidae" & Family != "Pelecanidae" &
    Family != "Gaviidae" & Family != "Podicipedidae")
bd_traits_full <- bn_7

totDet_f_2 <- totDet_f %>%
  inner_join(bn_7) %>%
  dplyr::select(-c(SPEC, CONF)) %>%
  dplyr::select(c(spp:BLFamilyEnglish))

bd_f <- semi_join(bd_a, totDet_f_2,
  by = c("SPECIES" = "spp"), copy = TRUE
)

# 5. Station-year format ----
# Wide format, one row per visit; n_count is visits per
# station-year. The result stays grouped by SS and survey_year.
bd_wide <- spread(bd_f, SPECIES, ABUND, fill = 0) %>%
  mutate(survey_year = year(DATE)) %>%
  group_by(SS, survey_year) %>%
  mutate(n_count = n()) %>%
  dplyr::select(c(SS:TIME, survey_year, n_count, MAXDUR:YHBL))

# 6. Community metrics ----

## 6.1 Abundance per station-year ----
# Detections summed over repeated visits in each year.
x <- bd_wide
x$survey_year <- format(as.Date(x$DATE, format = "%d/%m/%Y"), "%Y")
x <- x[-c(2:5, 7:11)]
x <- aggregate(. ~ SS + survey_year, x, sum)

z <- x[3:ncol(x)]
z <- z[, colSums(z[, c(3:ncol(z))]) > 0]
z <- z[, colSums(z) > 0]
z <- cbind(x[1:2], z)
x <- z

## 6.2 Taxonomic diversity ----
richness <- apply(x[-c(1:2)] > 0, 1, sum)

# Menhinick's index: species / sqrt(individuals).
n <- apply(x[-c(1:2)] > 0, 1, sum)
N <- apply(x[-c(1:2)], 1, sum)
menhIndx <- n / sqrt(N)

# Margalef's index: (species - 1) / log(individuals).
n <- apply(x[, -c(1:2)] > 0, 1, sum)
N <- apply(x[, -c(1:2)], 1, sum)
margIndx <- (n - 1) / log(N)

shan <- diversity(x[-c(1:2)], index = "shannon")

brillouin <- function(x) {
  N <- sum(x)
  (log(factorial(N)) - sum(log(factorial(x)))) / N
}
brill <- apply(x[-c(1:2)], 1, brillouin)

simp <- diversity(x[-c(1:2)], index = "simpson")

# Pielou-type evenness and Hill's ratio, as originally coded
# (both from the Simpson index).
S <- apply(x[-c(1:2)] > 0, 1, sum)
pilou <- diversity(x[-c(1:2)], index = "simpson") / log(S)
S <- apply(x[-c(1:2)] > 0, 1, sum)
hill <- exp(diversity(x[-c(1:2)], index = "simpson")) / S

bd_div <- data.frame(
  x[1:2], richness, menhIndx, margIndx, shan, brill, simp,
  pilou, hill
)

## 6.3 Functional diversity ----
# Diet, foraging stratum, pelagic, nocturnal and body mass traits
# from EltonTraits; FD::dbFD indices (Laliberte et al. 2014).
bd_tr <- bd_traits_full %>%
  dplyr::select(c(
    "SPEC", "Diet.Inv", "Diet.Vend",
    "Diet.Vect", "Diet.Vfish", "Diet.Vunk",
    "Diet.Scav", "Diet.Fruit", "Diet.Nect",
    "Diet.Seed", "Diet.PlantO", "Diet.5Cat",
    "ForStrat.watbelowsurf", "ForStrat.wataroundsurf",
    "ForStrat.ground", "ForStrat.understory", "ForStrat.midhigh",
    "ForStrat.canopy", "ForStrat.aerial", "PelagicSpecialist",
    "Nocturnal", "BodyMass.Value"
  )) %>%
  arrange(SPEC)

# Trait row names match the abundance column names.
traits <- bd_tr[, -1]
rownames(traits) <- bd_tr[, 1]
abund <- x
abund1 <- x[-c(1:2)]
abund2 <- data.matrix(abund1)
fd3 <- FD::dbFD(traits, abund2)
bd_funcDiv <- cbind(abund[1:2], fd3)

## 6.4 Combine metrics ----
bd_div$survey_year <- as.numeric(bd_div$survey_year)
bd_funcDiv$survey_year <- as.numeric(bd_funcDiv$survey_year)

bd_community <- bd_wide %>%
  dplyr::select(c(SS, survey_year:surveyType)) %>%
  distinct() %>%
  inner_join(bd_div) %>%
  left_join(bd_funcDiv) %>%
  dplyr::select(-c(CWM.Diet.Inv:CWM.BodyMass.Value))

# 7. Station locations ----
# bd_wide is grouped by SS and survey_year, so survey_year is kept.
ss_xy <- bd_wide %>%
  dplyr::select(SS, x, y) %>%
  distinct()
ss_xy <- st_as_sf(ss_xy, coords = c("x", "y"), crs = 4326)

# 8. Check and save ----
# Each output is compared with its file of record before saving.
# If the rebuild is equivalent but not bit-identical (see notes),
# the file of record is copied instead, so downstream inputs and
# results do not change.
dir.create(out_bird_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_xy_dir, showWarnings = FALSE, recursive = TRUE)

#' Save an object, or keep its file of record if equivalent
#'
#' @param new object. The rebuilt object.
#' @param out_file character. Path of the .rData file to write.
#' @param reference_file character. The file of record.
#' @return character, invisibly: the check status.
#'
#' @example
#' # save_checked(bd_community, "out/bd_community.rData", ref)
save_checked <- function(new, out_file, reference_file) {
  object <- deparse(substitute(new))
  status <- check_against_reference(new, reference_file,
    object = object,
    tolerance = reference_tolerance,
    accept_mismatch = accept_reference_mismatch
  )
  if (status == "equivalent") {
    file.copy(reference_file, out_file, overwrite = TRUE)
    cat("  Kept the file of record as", out_file, "\n")
  } else {
    save_env <- new.env()
    assign(object, new, envir = save_env)
    save(list = object, envir = save_env, file = out_file)
  }
  invisible(status)
}

save_checked(
  bd_community, file.path(out_bird_dir, "bd_community.rData"),
  ref_community
)
xy_status <- save_checked(
  ss_xy, file.path(out_xy_dir, "ss_xy.rData"), ref_xy
)

# The shapefile is written from the saved object, so it matches the
# .rData file whichever version was kept.
load(file.path(out_xy_dir, "ss_xy.rData")) # ss_xy
st_write(ss_xy, file.path(out_xy_dir, "ss_xy.shp"),
  delete_dsn = TRUE, quiet = TRUE
)

# End of script ----
