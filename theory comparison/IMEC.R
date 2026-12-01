## IMEC theory comparison (coding = IMEC/IMEC.docx, state 2026-11-17)
## Maier, van Dongen & Borsboom (2023). Ising Model of Explanatory Coherence.

## Each edge is tagged by type:
##   direct = follows from the hypothesis alone
##   joint  = hypothesis co-explains together with another one (weight already split)
##   aux    = needs one auxiliary assumption (rule: .5)
##   contra = contradiction (-4)

library(IsingSampler)  # IsingLikelihood()
library(qgraph)
library(IMEC)

## ---- Phenomena and evidence (thresholds) ------------------------------------
phen <- c("A1", "A2", "A3", "B", "C", "D", "E", "F")
ev_default <- c(A1 = 2,  # emotion blends co-occur
                A2 = 2,  # mixed emotions co-occur
                A3 = 2,  # valence antonyms (happy-sad) co-occur (contested)
                B  = 2,  # mixed emotions correlate negatively
                C  = 1,  # L-shape (antonyms, strictly unipolar; contested)
                D  = 2,  # emotion blends correlate positively
                E  = 2,  # positive blends correlate more strongly than negative
                F  = 1)  # appraisal overlap predicts co-occurrence (contested)

## ---- Propositions ------------------------------------------------------------
theories <- list(
  NW  = c("NW1", "NW2"),   # NW1 overlapping causal networks; NW2 opposing components inhibit
  BI  = c("BI1"),          # BI1 one point in bipolar valence x arousal space
  AIM = c("AIM1", "AIM2"), # AIM1 two all-to-all self-exciting pools; AIM2 inhibition between pools
  AP  = c("AP1", "AP2")    # AP1 appraisal sets, multiple activated -> co-occurrence; AP2 conflict -> mixed
)

## ---- Edges (effective weights, as in IMEC.docx) -----------------------------
edges <- read.table(header = TRUE, stringsAsFactors = FALSE, text = "
  from  to   weight type
  NW1   A1   1      direct
  NW1   A2   1      direct
  NW1   A3   1      direct
  NW1   B    .5     joint
  NW1   C    .5     joint
  NW1   D    1      direct
  NW1   E    .5     aux
  NW1   F    .5     aux
  NW2   B    .5     joint
  NW2   C    .5     joint
  BI1   A1   .5     aux
  BI1   A2   .5     aux
  BI1   A3   -4     contra
  BI1   B    .5     aux
  BI1   C    1      direct
  BI1   D    .5     aux
  BI1   E    .5     aux
  AIM1  A1   .5     aux
  AIM1  A2   .5     joint
  AIM1  A3   .5     joint
  AIM1  C    .5     joint
  AIM1  D    .5     aux
  AIM2  A2   .5     joint
  AIM2  A3   .5     joint
  AIM2  B    1      direct
  AIM2  C    .5     joint
  AP1   A1   1      direct
  AP1   D    .5     aux
  AP1   E    .5     aux
  AP1   F    1      direct
  AP2   A2   1      direct
  AP2   A3   1      direct
  BI1   AIM1 -4     contra
")

## ---- Build the weight matrix -------------------------------------------------
## v = list of variant switches:
##   aux_factor   multiplies all 'aux' edges (e.g., .5 -> .25 or .75)
build <- function(ev = ev_default, v = list()) {
  e <- edges
  if (!is.null(v$extra)) e <- rbind(e, v$extra)
  if (!is.null(v$aux_factor)) e$weight[e$type == "aux"] <- e$weight[e$type == "aux"] * v$aux_factor
  props <- unlist(theories, use.names = FALSE)
  if (isTRUE(v$no_competition)) e <- e[!(e$from %in% props & e$to %in% props), ]
  nodes <- c(props, phen)
  W <- matrix(0, length(nodes), length(nodes), dimnames = list(nodes, nodes))
  for (i in seq_len(nrow(e))) W[e$from[i], e$to[i]] <- W[e$to[i], e$from[i]] <- e$weight[i]
  list(W = W, ev = ev)
}

main <- build()

# check network
print(main$W)

## ===========================================================================

## ---- 1. Figures -------------------------------------------------------------------
lab <- colnames(main$W)
grp <- factor(c(rep(c("Network theory", "Bipolar valence", "Affective Ising Model",
                      "Appraisal account of mixed emotions"), lengths(theories)),
                rep("Phenomena", length(phen))),
              levels = c("Network theory", "Bipolar valence", "Affective Ising Model",
                         "Appraisal account of mixed emotions", "Phenomena"))
lay <- rbind(cbind(c(-1, -.6), 2),                          # NW  top-left
             cbind(-.8, -2),                                # BI  bottom-left
             cbind(c(.6, 1), -2),                           # AIM bottom-right
             cbind(c(.6, 1), 2),                            # AP  top-right
             cbind(seq(-1, 1, length.out = length(phen)), 0))

cols <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "grey85")

png("theory comparison/imec_network.png", width = 2800, height = 1600, res = 200)
layout(matrix(1:2, nrow = 1), widths = c(3, 1.5))   # left: network, right: legend

qgraph(main$W, layout = lay, labels = lab, groups = grp,
       shape = ifelse(lab %in% phen, "square", "circle"),
       color = cols, posCol = "#0072B2", negCol = "#D55E00",
       vsize = 7, label.cex = 1.1, legend = FALSE)

par(mar = c(0, 0, 0, 0)); plot.new()
legend("left",
       legend = c("Network theory", "Bipolar valence", "Affective Ising Model",
                  "Appraisal account of mixed emotions", "Phenomena"),
       pch = 21, pt.bg = cols, pt.cex = 2.5, cex = 1.5, bty = "n", y.intersp = 1.6)
dev.off()


## ---- 2. Main analysis ----------------------------------------------------------
props <- unlist(theories, use.names = FALSE)
r <- computeIMEC(main$W, main$ev[phen], phen, theory1 = props)  # all propositions as "theory1"
P <- setNames(r$ExplanatoryCoherenceT1[[2]], props)
sapply(theories, function(h) round(mean(P[h]),3))
# NW    BI   AIM    AP 
# 0.934 0.007 0.992 0.988 

round(P, 3)
# NW1   NW2   BI1  AIM1  AIM2   AP1   AP2 
# 1.000 0.867 0.007 0.993 0.991 0.996 0.980 


