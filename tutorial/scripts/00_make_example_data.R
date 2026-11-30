# ==============================================================================
# 00_make_example_data.R
#
# Builds the simulated CellProfiler export shipped in tutorial/data/.
#
# The tutorial needs a dataset that (a) has the exact column structure
# ProcessCellprofilerData() expects from a CellProfiler Iba1 pipeline, and
# (b) contains real morphological structure, so that clustering and enrichment
# recover something interpretable rather than noise. Nothing here is
# experimental data: it is a generative model of rat cortical microglia at
# day 3 after MCAo, written so every planted effect is auditable.
#
# Design
#   6 images: 3 Sham, 3 MCAo (one image per animal, 200 cells each).
#   In MCAo images a lesion centre is placed in the image; each cell's
#   morphological state is drawn with a probability that depends on its
#   distance from that centre. In Sham images cells are almost all ramified.
#
#   Three latent states, parameterised in micrometres from published rat
#   cortical Iba1 morphometry, then back-converted to PIXELS (the unit a
#   CellProfiler export is actually in) so that scale_bar = 0.454 in the
#   tutorial reproduces the micrometre values.
#
#     ramified      large, highly branched arbor, small soma
#     hypertrophic  thickened shorter processes, enlarged soma
#     amoeboid      process retraction, round enlarged soma
#
# Reproducible: set.seed(42) below. Re-running overwrites tutorial/data/.
# ==============================================================================

set.seed(42)

out_dir <- file.path("tutorial", "data")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

SCALE_BAR <- 0.454   # µm per pixel; the tutorial passes this to the importer
IMG_W     <- 2048    # image width  (pixels)
IMG_H     <- 2048    # image height (pixels)
N_PER_IMG <- 200

images <- data.frame(
  ImageNumber = 1:6,
  Animal      = c("R01", "R02", "R03", "R04", "R05", "R06"),
  Condition   = c("Sham", "Sham", "Sham", "MCAo", "MCAo", "MCAo"),
  stringsAsFactors = FALSE
)

# Lesion centre per image (NA for sham). Placed off-centre so distance to
# lesion is not simply distance to image centre.
lesion_x <- c(NA, NA, NA,  620,  1430,  900)
lesion_y <- c(NA, NA, NA,  700,   620, 1380)

# ---- state-specific morphology, in MICROMETRES ------------------------------
# Each entry: mean and sd. Values chosen to sit inside the ranges reported for
# rat cortical Iba1+ microglia; the point is the contrast between states, not
# the absolute calibration of any one number.
params <- list(
  ramified = list(
    area_cell   = c(620,  130),   # µm^2, convex-ish arbor footprint
    area_soma   = c(62,    11),   # µm^2
    skel_len    = c(205,   42),   # µm, total skeleton length
    endpoints   = c(24,     5),   # branch end points
    trunks      = c(5.4,  1.1),   # primary processes leaving the soma
    nontrunk    = c(17,    4.5),
    solidity_c  = c(0.33, 0.06),  # arbor is open -> low solidity
    formfac_c   = c(0.13, 0.04),  # 4*pi*A/P^2, low for branched shapes
    ecc_cell    = c(0.62, 0.14),
    solidity_s  = c(0.95, 0.02),  # soma itself is compact
    formfac_s   = c(0.88, 0.05),
    intensity   = c(0.32, 0.07)
  ),
  hypertrophic = list(
    area_cell   = c(430,   95),
    area_soma   = c(95,    16),
    skel_len    = c(118,   28),
    endpoints   = c(12,   3.4),
    trunks      = c(4.3,  1.0),
    nontrunk    = c(7.6,  2.6),
    solidity_c  = c(0.49, 0.07),
    formfac_c   = c(0.27, 0.06),
    ecc_cell    = c(0.57, 0.14),
    solidity_s  = c(0.94, 0.02),
    formfac_s   = c(0.85, 0.05),
    intensity   = c(0.46, 0.09)
  ),
  amoeboid = list(
    area_cell   = c(205,   48),
    area_soma   = c(126,   22),
    skel_len    = c(46,    14),
    endpoints   = c(3.6,  1.5),
    trunks      = c(2.4,  0.8),
    nontrunk    = c(1.4,  1.0),
    solidity_c  = c(0.80, 0.07),
    formfac_c   = c(0.62, 0.10),
    ecc_cell    = c(0.46, 0.15),
    solidity_s  = c(0.96, 0.02),
    formfac_s   = c(0.91, 0.04),
    intensity   = c(0.61, 0.10)
  )
)

rnorm_b <- function(n, mu_sd, lo = -Inf, hi = Inf) {
  pmin(pmax(rnorm(n, mu_sd[1], mu_sd[2]), lo), hi)
}

# ---- state assignment -------------------------------------------------------
# MCAo: probability of amoeboid decays with distance from the lesion centre,
# probability of ramified rises. This is what makes the spatial plots and the
# density plots in the tutorial show a real gradient.
assign_state <- function(d_norm, condition) {
  if (condition == "Sham") {
    return(sample(c("ramified", "hypertrophic"), 1, prob = c(0.93, 0.07)))
  }
  p_amo <- exp(-(d_norm / 0.28)^2)                 # steep near the core
  p_hyp <- exp(-((d_norm - 0.42) / 0.26)^2)        # peaks in the penumbra
  p_ram <- 1 / (1 + exp(-(d_norm - 0.55) / 0.12))  # dominates distally
  p <- c(amoeboid = p_amo, hypertrophic = p_hyp, ramified = p_ram)
  sample(names(p), 1, prob = p / sum(p))
}

soma_rows <- list()
cell_rows <- list()
truth_rows <- list()

for (i in seq_len(nrow(images))) {
  img  <- images$ImageNumber[i]
  cond <- images$Condition[i]
  n    <- N_PER_IMG

  # Cell positions (pixels). Mild clustering so the density plots are not
  # a flat uniform field.
  cx <- runif(n, 0.04 * IMG_W, 0.96 * IMG_W)
  cy <- runif(n, 0.04 * IMG_H, 0.96 * IMG_H)

  if (cond == "MCAo") {
    # Microglia accumulate toward the lesion: resample a third of the cells
    # from a gaussian around the lesion centre.
    k <- round(n / 3)
    idx <- sample(n, k)
    cx[idx] <- pmin(pmax(rnorm(k, lesion_x[i], 0.13 * IMG_W), 10), IMG_W - 10)
    cy[idx] <- pmin(pmax(rnorm(k, lesion_y[i], 0.13 * IMG_H), 10), IMG_H - 10)
    d <- sqrt((cx - lesion_x[i])^2 + (cy - lesion_y[i])^2)
    d_norm <- d / sqrt(IMG_W^2 + IMG_H^2) * 2        # ~0 at core, ~1 far
  } else {
    d_norm <- rep(1, n)
  }

  state <- vapply(seq_len(n), function(j) assign_state(d_norm[j], cond), character(1))

  # ---- draw morphology per cell, in µm, then convert to pixels -------------
  A_cell <- numeric(n); A_soma <- numeric(n); SKL <- numeric(n)
  EP <- numeric(n); TR <- numeric(n); NTR <- numeric(n)
  SOL_c <- numeric(n); FF_c <- numeric(n); ECC_c <- numeric(n)
  SOL_s <- numeric(n); FF_s <- numeric(n); INT <- numeric(n)

  for (j in seq_len(n)) {
    p <- params[[state[j]]]
    # One shared latent "size/complexity" factor per cell couples arbor area,
    # skeleton length and branch number, as they covary in real data instead
    # of being independent.
    z <- rnorm(1)
    A_cell[j] <- max(40,  p$area_cell[1] + z * 0.65 * p$area_cell[2] + rnorm(1, 0, 0.75 * p$area_cell[2]))
    SKL[j]    <- max(8,   p$skel_len[1]  + z * 0.70 * p$skel_len[2]  + rnorm(1, 0, 0.70 * p$skel_len[2]))
    EP[j]     <- max(0, round(p$endpoints[1] + z * 0.70 * p$endpoints[2] + rnorm(1, 0, 0.70 * p$endpoints[2])))
    TR[j]     <- max(1, round(rnorm_b(1, p$trunks)))
    NTR[j]    <- max(0, round(rnorm_b(1, p$nontrunk)))
    A_soma[j] <- max(18,  rnorm_b(1, p$area_soma))
    SOL_c[j]  <- rnorm_b(1, p$solidity_c, 0.05, 0.99)
    FF_c[j]   <- rnorm_b(1, p$formfac_c,  0.01, 1.00)
    ECC_c[j]  <- rnorm_b(1, p$ecc_cell,   0.01, 0.99)
    SOL_s[j]  <- rnorm_b(1, p$solidity_s, 0.40, 0.995)
    FF_s[j]   <- rnorm_b(1, p$formfac_s,  0.20, 1.00)
    INT[j]    <- rnorm_b(1, p$intensity,  0.02, 1.00)
  }

  # Perimeter from area and form factor: FF = 4*pi*A / P^2  =>  P = sqrt(4*pi*A/FF)
  P_cell <- sqrt(4 * pi * A_cell / FF_c)
  P_soma <- sqrt(4 * pi * A_soma / FF_s)

  # Axis lengths from an equivalent ellipse of the same area and eccentricity
  ell_axes <- function(A, ecc) {
    b_over_a <- sqrt(pmax(1e-6, 1 - ecc^2))
    a <- sqrt(A / (pi * b_over_a))
    cbind(major = 2 * a, minor = 2 * a * b_over_a)
  }
  ax_c <- ell_axes(A_cell, ECC_c)
  ax_s <- ell_axes(A_soma, rnorm_b(n, c(0.42, 0.14), 0.01, 0.95))

  # Feret diameters: max tracks the arbor span, min the core width
  Feret_max_c <- ax_c[, "major"] * runif(n, 1.02, 1.22)
  Feret_min_c <- ax_c[, "minor"] * runif(n, 0.80, 0.99)
  Feret_max_s <- ax_s[, "major"] * runif(n, 1.00, 1.10)
  Feret_min_s <- ax_s[, "minor"] * runif(n, 0.88, 1.00)

  # µm -> pixels (CellProfiler exports pixels; the tutorial rescales)
  L <- function(x) x / SCALE_BAR
  A <- function(x) x / SCALE_BAR^2

  fn <- sprintf("%s_%s_Iba1.png", images$Animal[i], cond)
  pn <- "tutorial/data/images"

  # --------------------------- SOMA table ----------------------------------
  # Column names follow a CellProfiler export: AreaShape_*, Location_*,
  # Intensity_*, ObjectSkeleton_*. The importer strips those prefixes, adds
  # the _soma suffix, and renames the four ObjectSkeleton_* columns to
  # Endpoints / Non_Trunk_Branch / Trunk_Branch / Skeleton_Length.
  soma_rows[[i]] <- data.frame(
    ImageNumber                   = img,
    ObjectNumber                  = seq_len(n),
    FileName_OG_Iba               = fn,
    PathName_OG_Iba               = pn,
    Width_OG_Iba                  = IMG_W,
    Height_OG_Iba                 = IMG_H,
    AreaShape_Area                = round(A(A_soma), 2),
    AreaShape_Perimeter           = round(L(P_soma), 3),
    AreaShape_MajorAxisLength     = round(L(ax_s[, "major"]), 3),
    AreaShape_MinorAxisLength     = round(L(ax_s[, "minor"]), 3),
    AreaShape_MaxFeretDiameter    = round(L(Feret_max_s), 3),
    AreaShape_MinFeretDiameter    = round(L(Feret_min_s), 3),
    AreaShape_FormFactor          = round(FF_s, 4),
    AreaShape_Solidity            = round(SOL_s, 4),
    AreaShape_Extent              = round(rnorm_b(n, c(0.70, 0.07), 0.2, 0.99), 4),
    AreaShape_Compactness         = round(1 / pmax(0.05, FF_s) * runif(n, 0.95, 1.05), 4),
    AreaShape_Center_X            = round(cx, 2),   # dropped by the importer
    AreaShape_Center_Y            = round(cy, 2),   # dropped by the importer
    Location_Center_X             = round(cx, 2),   # kept as Center_X_soma.1
    Location_Center_Y             = round(cy, 2),   # kept as Center_Y_soma.1
    Intensity_MeanIntensity_OG_Iba       = round(INT, 4),
    Intensity_IntegratedIntensity_OG_Iba = round(INT * A(A_soma), 2),
    ObjectSkeleton_NumberBranchEnds_MorphologicalSkeleton_Iba        = EP,
    ObjectSkeleton_NumberNonTrunkBranches_MorphologicalSkeleton_Iba  = NTR,
    ObjectSkeleton_NumberTrunks_MorphologicalSkeleton_Iba            = TR,
    ObjectSkeleton_TotalObjectSkeletonLength_MorphologicalSkeleton_Iba = round(L(SKL), 3),
    stringsAsFactors = FALSE
  )

  # --------------------------- CELL table ----------------------------------
  cell_rows[[i]] <- data.frame(
    ImageNumber                = img,
    ObjectNumber               = seq_len(n),
    FileName_OG_Iba            = fn,
    PathName_OG_Iba            = pn,
    Width_OG_Iba               = IMG_W,
    Height_OG_Iba              = IMG_H,
    AreaShape_Area             = round(A(A_cell), 2),
    AreaShape_ConvexArea       = round(A(A_cell / pmax(0.05, SOL_c)), 2),
    AreaShape_Perimeter        = round(L(P_cell), 3),
    AreaShape_MajorAxisLength  = round(L(ax_c[, "major"]), 3),
    AreaShape_MinorAxisLength  = round(L(ax_c[, "minor"]), 3),
    AreaShape_MaxFeretDiameter = round(L(Feret_max_c), 3),
    AreaShape_MinFeretDiameter = round(L(Feret_min_c), 3),
    AreaShape_FormFactor       = round(FF_c, 4),
    AreaShape_Solidity         = round(SOL_c, 4),
    AreaShape_Eccentricity     = round(ECC_c, 4),
    AreaShape_Extent           = round(rnorm_b(n, c(0.42, 0.10), 0.05, 0.95), 4),
    AreaShape_Compactness      = round(1 / pmax(0.05, FF_c) * runif(n, 0.95, 1.05), 4),
    Location_Center_X          = round(cx, 2),
    Location_Center_Y          = round(cy, 2),
    Intensity_MeanIntensity_OG_Iba = round(INT * runif(n, 0.9, 1.1), 4),
    Neighbors_NumberOfNeighbors_Adjacent = rpois(n, 1.8),
    stringsAsFactors = FALSE
  )

  truth_rows[[i]] <- data.frame(
    ImageNumber = img, ObjectNumber = seq_len(n),
    true_state = state,
    dist_to_lesion_px = if (cond == "MCAo") round(sqrt((cx - lesion_x[i])^2 + (cy - lesion_y[i])^2), 1) else NA_real_,
    stringsAsFactors = FALSE
  )
}

soma <- do.call(rbind, soma_rows)
cell <- do.call(rbind, cell_rows)
truth <- do.call(rbind, truth_rows)

# A few missing values and one duplicated-looking extreme cell, so that
# CleanAssayMatrix() and FilterOutliers() have something to do in the tutorial
# instead of being demonstrated on perfect data.
na_idx <- sample(nrow(cell), 12)
cell$AreaShape_Solidity[na_idx] <- NA
out_idx <- sample(nrow(cell), 6)
cell$AreaShape_Area[out_idx] <- cell$AreaShape_Area[out_idx] * runif(6, 7, 11)
soma$ObjectSkeleton_TotalObjectSkeletonLength_MorphologicalSkeleton_Iba[out_idx] <-
  soma$ObjectSkeleton_TotalObjectSkeletonLength_MorphologicalSkeleton_Iba[out_idx] * runif(6, 5, 8)

write.table(soma, file.path(out_dir, "example_Soma_Iba.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NaN")
write.table(cell, file.path(out_dir, "example_Cell_Iba.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE, na = "NaN")

# Sample sheet, joined in the tutorial with AddMetaData()
sample_sheet <- data.frame(
  ImageNumber_cell = images$ImageNumber,
  Animal           = images$Animal,
  Condition        = images$Condition,
  Hemisphere       = c("Left", "Left", "Left", "Right", "Right", "Right"),
  DaysPostSurgery  = c(3, 3, 3, 3, 3, 3),
  stringsAsFactors = FALSE
)
write.csv(sample_sheet, file.path(out_dir, "example_sample_sheet.csv"), row.names = FALSE)

# Ground-truth labels: not used by the pipeline, kept so the tutorial can
# honestly check whether the unsupervised clusters recover the planted states.
write.csv(truth, file.path(out_dir, "example_ground_truth.csv"), row.names = FALSE)

# ---- synthetic Iba1-like background images, for PlotImageSpatial() ----------
img_dir <- file.path(out_dir, "images")
if (!dir.exists(img_dir)) dir.create(img_dir, recursive = TRUE)
if (requireNamespace("png", quietly = TRUE)) {
  SMALL <- 512                      # stored downsampled to keep the repo light
  for (i in seq_len(nrow(images))) {
    sub <- truth[truth$ImageNumber == images$ImageNumber[i], ]
    xy  <- soma[soma$ImageNumber == images$ImageNumber[i], c("Location_Center_X", "Location_Center_Y")]
    m <- matrix(0.06, SMALL, SMALL)
    m <- m + matrix(runif(SMALL^2, 0, 0.04), SMALL, SMALL)   # background noise
    gx <- round(xy[[1]] / IMG_W * SMALL); gy <- round(xy[[2]] / IMG_H * SMALL)
    for (j in seq_along(gx)) {
      r <- if (sub$true_state[j] == "amoeboid") 3 else if (sub$true_state[j] == "hypertrophic") 4 else 6
      xs <- max(1, gx[j] - r):min(SMALL, gx[j] + r)
      ys <- max(1, gy[j] - r):min(SMALL, gy[j] + r)
      for (xx in xs) for (yy in ys) {
        d <- sqrt((xx - gx[j])^2 + (yy - gy[j])^2)
        if (d <= r) m[yy, xx] <- min(1, m[yy, xx] + 0.75 * exp(-(d / (r / 1.6))^2))
      }
    }
    m <- round(m * 24) / 24          # quantise: keeps the repo light
    fn_i <- sprintf("%s_%s_Iba1.png", images$Animal[i], images$Condition[i])
    png::writePNG(m, file.path(img_dir, fn_i))
  }
}

cat(sprintf("Wrote %d cells across %d images to %s\n", nrow(cell), nrow(images), out_dir))
cat(sprintf("  soma: %d columns, cell: %d columns\n", ncol(soma), ncol(cell)))
cat("  planted state counts:\n")
print(table(truth$true_state, soma$ImageNumber))
