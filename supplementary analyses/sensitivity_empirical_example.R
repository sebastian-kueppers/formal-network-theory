##################################################
##################################################
#Sensitivity analyses for the empirical example
#
#b) relative frequency of activating situations (dist.goal.activation)

#Networks: empirical example/top_emotion_networks_ising.RDS
#Main simulation: empirical example/simulation/simulation.R
#Model: model/model_1_1_3.R
##################################################
##################################################

source("model/model_1_1_3.R")

library(ggplot2)
library(dplyr)
library(patchwork)
library(igraph)
library(qgraph)
library(png)
library(grid)

for (f in list.files("helpers", pattern = "\\.R$", full.names = TRUE)) source(f)

out.dir <- "supplementary analyses/output"
dir.create(out.dir, recursive = TRUE, showWarnings = FALSE)

#TRUE: run the simulations and save them; FALSE: load them from out.dir
run.sim <- FALSE

##################################################
##################################################
#Parameter settings
##################################################
##################################################

ising_nets <- readRDS("empirical example/top_emotion_networks_ising.RDS")

#node threshold (fixed for all pairs; the estimated intercepts are not used)
THRESHOLD <- -0.4

#main simulation (as in empirical example/simulation/simulation.R)
fixed.par <- list(
  emotion.model = "existing.network",
  network.coding = "0/1",
  threshold.E1 = THRESHOLD, threshold.E2 = THRESHOLD,
  beta = 1,
  dist.goal.activation = c(0.45, 0.45, 0.1),
  n.Glauber = 10000,
  n.goal.activation = 10000
)

#one seed per pair (as in simulation.R)
seeds  <- c(love_sadness = 1, enjoyment_joy = 2, anxiety_frustration = 3)
labels <- c(love_sadness = "love / sadness", enjoyment_joy = "enjoyment / joy",
            anxiety_frustration = "anxiety / frustration")
pair.names <- names(seeds)

#sensitivity conditions: parameters that replace the main settings (same for all pairs)
sens.par <- list(
  b_both20 = list(dist.goal.activation = c(0.40, 0.40, 0.20)),
  b_both05 = list(dist.goal.activation = c(0.475, 0.475, 0.05))
)

##################################################
##################################################
#Simulation functions
##################################################
##################################################

simulate_pair <- function(pair, condition = NULL, seed = seeds[[pair]], ...) {
  net  <- ising_nets[[pair]]
  args <- modifyList(c(fixed.par,
                       list(existing.network = net$net.custom.target3.2,
                            names.E1 = net$names.E1, names.E2 = net$names.E2)),
                     if (is.null(condition)) list() else sens.par[[condition]])
  args <- modifyList(args, list(...))
  set.seed(seed)
  sim <- do.call(cooccurrence.model, args)
  sim$pair <- pair
  sim$condition <- if (is.null(condition)) "main" else condition
  sim$settings <- args[setdiff(names(args), "existing.network")]
  sim
}

if (run.sim) {
  sens <- lapply(setNames(names(sens.par), names(sens.par)), function(cond)
    lapply(setNames(pair.names, pair.names), function(pair) simulate_pair(pair, cond)))
  saveRDS(sens, file.path(out.dir, "empirical_sensitivity_sims_1-1-3.rds"))
} else {
  sens <- readRDS(file.path(out.dir, "empirical_sensitivity_sims_1-1-3.rds"))
}

#main simulation from simulation.R as reference
sens <- c(list(main = readRDS(
  "empirical example/simulation/results/cooccurrence_sims_threshold-0-4_m1-1-3.rds")),
  sens)
conditions <- names(sens)

#pair objects for the helpers (adds kind as factor and MIN)
sens.p <- lapply(sens, function(cond)
  lapply(setNames(pair.names, pair.names), function(pair)
    prep_pair(cond[[pair]], ising_nets[[pair]]$names.E1, ising_nets[[pair]]$names.E2,
              labels[[pair]])))

###check, whether settings are correct
lapply(sens[names(sens.par)], function(cond) sapply(cond, function(s)
  s$settings$dist.goal.activation))
lapply(sens.p, function(cond) sapply(cond, function(p) table(p$data$kind)))

# --> Yes, all correct.

##################################################
##################################################
#Simulation for mixed emotions (love / sadness)
#a) emotions co-occur, especially in multi-goal situations
#b) mixed emotions correlate negatively
#c) the negative correlation in b) is L-shaped
##################################################
##################################################

###a) MIN is higher in E1E2 than in E1 or E2
min.mixed <- bind_rows(lapply(conditions, function(cond)
  mutate(mean_by_kind(sens.p[[cond]]$love_sadness$data, "MIN"), condition = cond)))
min.mixed
# A tibble: 9 × 6
# kind   mean    sd     se     n condition
# <fct> <dbl> <dbl>  <dbl> <int> <chr>    
#   1 E1     2.78  1.45 0.0216  4500 main     
# 2 E2     2.56  1.48 0.0221  4500 main     
# 3 E1E2   4.92  2.73 0.0865  1000 main     
# 4 E1     2.78  1.46 0.0230  4000 b_both20 
# 5 E2     2.55  1.48 0.0235  4000 b_both20 
# 6 E1E2   4.95  2.73 0.0609  2000 b_both20 
# 7 E1     2.79  1.45 0.0210  4750 b_both05 
# 8 E2     2.54  1.47 0.0214  4750 b_both05 
# 9 E1E2   4.86  2.73 0.122    500 b_both05 


###b) overall negative correlation
cor.mixed <- bind_rows(lapply(conditions, function(cond)
  mutate(cor_by_kind(sens.p[[cond]]$love_sadness$data), condition = cond)))
cor.mixed
# set     n      r   ci.l   ci.u             p condition
# 1  overall 10000 -0.229 -0.247 -0.210 7.271180e-119      main
# 2       E1  4500  0.040  0.011  0.069  6.978382e-03      main
# 3       E2  4500  0.228  0.200  0.256  3.561642e-54      main
# 4     E1E2  1000  0.473  0.424  0.520  5.207630e-57      main
# 5  overall 10000 -0.138 -0.157 -0.119  9.949136e-44  b_both20
# 6       E1  4000  0.038  0.007  0.068  1.764692e-02  b_both20
# 7       E2  4000  0.233  0.203  0.262  2.728341e-50  b_both20
# 8     E1E2  2000  0.458  0.423  0.492 2.382692e-104  b_both20
# 9  overall 10000 -0.281 -0.298 -0.262 3.472958e-180  b_both05
# 10      E1  4750  0.041  0.013  0.070  4.227956e-03  b_both05
# 11      E2  4750  0.222  0.195  0.249  4.875592e-54  b_both05
# 12    E1E2   500  0.515  0.448  0.577  2.912509e-35  b_both05

###c) L-shape (judged visually)
lshape.mixed <- lapply(setNames(conditions, conditions), function(cond)
  test_lshape(sens.p[[cond]]$love_sadness, overall.line = FALSE,
              emotions = c("love", "sadness")))
# --- love / sadness: L-shape (C) ---
#   set               model     n estimate    se   ci.l   ci.u             p
# E1   stateE2 ~ stateE1  4500    0.016 0.006  0.004  0.028  6.978382e-03
# E2   stateE1 ~ stateE2  4500    0.141 0.009  0.123  0.159  3.561642e-54
# overall r(stateE1, stateE2) 10000   -0.229    NA -0.247 -0.210 7.271180e-119
# Overall correlation negative (r < 0, p < .05): TRUE 
# --- love / sadness: L-shape (C) ---
#   set               model     n estimate    se   ci.l   ci.u            p
# E1   stateE2 ~ stateE1  4000    0.015 0.006  0.003  0.027 1.764692e-02
# E2   stateE1 ~ stateE2  4000    0.142 0.009  0.124  0.161 2.728341e-50
# overall r(stateE1, stateE2) 10000   -0.138    NA -0.157 -0.119 9.949136e-44
# Overall correlation negative (r < 0, p < .05): TRUE 
# --- love / sadness: L-shape (C) ---
#   set               model     n estimate    se   ci.l   ci.u             p
# E1   stateE2 ~ stateE1  4750    0.017 0.006  0.005  0.028  4.227956e-03
# E2   stateE1 ~ stateE2  4750    0.137 0.009  0.120  0.154  4.875592e-54
# overall r(stateE1, stateE2) 10000   -0.281    NA -0.298 -0.262 3.472958e-180
# Overall correlation negative (r < 0, p < .05): TRUE 

lshape.res <- bind_rows(lapply(conditions, function(cond)
  mutate(attr(lshape.mixed[[cond]], "lshape"), condition = cond)))
lshape.res
# set               model     n estimate    se   ci.l   ci.u             p condition
# 1      E1   stateE2 ~ stateE1  4500    0.016 0.006  0.004  0.028  6.978382e-03      main
# 2      E2   stateE1 ~ stateE2  4500    0.141 0.009  0.123  0.159  3.561642e-54      main
# 3 overall r(stateE1, stateE2) 10000   -0.229    NA -0.247 -0.210 7.271180e-119      main
# 4      E1   stateE2 ~ stateE1  4000    0.015 0.006  0.003  0.027  1.764692e-02  b_both20
# 5      E2   stateE1 ~ stateE2  4000    0.142 0.009  0.124  0.161  2.728341e-50  b_both20
# 6 overall r(stateE1, stateE2) 10000   -0.138    NA -0.157 -0.119  9.949136e-44  b_both20
# 7      E1   stateE2 ~ stateE1  4750    0.017 0.006  0.005  0.028  4.227956e-03  b_both05
# 8      E2   stateE1 ~ stateE2  4750    0.137 0.009  0.120  0.154  4.875592e-54  b_both05
# 9 overall r(stateE1, stateE2) 10000   -0.281    NA -0.298 -0.262 3.472958e-180  b_both05

##################################################
##################################################
#Simulation for positive (enjoyment / joy) and negative (anxiety / frustration) blends
#a) emotions co-occur, especially in multi-goal situations
#d) emotion blends correlate positively
#e) correlation of emotion blends is higher for positive than negative emotions
#f) appraisal overlap predicts emotion co-occurrence
##################################################
##################################################

###a) MIN is higher in E1E2 than in E1 or E2
min.blends <- bind_rows(lapply(conditions, function(cond) bind_rows(
  mutate(mean_by_kind(sens.p[[cond]]$enjoyment_joy$data, "MIN"),
         cell = "positive", condition = cond),
  mutate(mean_by_kind(sens.p[[cond]]$anxiety_frustration$data, "MIN"),
         cell = "negative", condition = cond))))
print(min.blends, n = Inf)
# # A tibble: 18 × 7
# kind   mean    sd     se     n cell     condition
# <fct> <dbl> <dbl>  <dbl> <int> <chr>    <chr>    
#   1 E1     8.05  4.11 0.0613  4500 positive main     
# 2 E2     7.66  3.98 0.0593  4500 positive main     
# 3 E1E2   7.93  4.08 0.129   1000 positive main     
# 4 E1     6.79  3.67 0.0547  4500 negative main     
# 5 E2     7.13  3.85 0.0574  4500 negative main     
# 6 E1E2   7.39  3.85 0.122   1000 negative main     
# 7 E1     8.06  4.12 0.0651  4000 positive b_both20 
# 8 E2     7.65  3.98 0.0629  4000 positive b_both20 
# 9 E1E2   7.99  4.10 0.0917  2000 positive b_both20 
# 10 E1     6.81  3.67 0.0581  4000 negative b_both20 
# 11 E2     7.15  3.83 0.0605  4000 negative b_both20 
# 12 E1E2   7.36  3.97 0.0888  2000 negative b_both20 
# 13 E1     8.06  4.11 0.0596  4750 positive b_both05 
# 14 E2     7.68  3.98 0.0577  4750 positive b_both05 
# 15 E1E2   7.81  4.11 0.184    500 positive b_both05 
# 16 E1     6.79  3.69 0.0535  4750 negative b_both05 
# 17 E2     7.10  3.83 0.0556  4750 negative b_both05 
# 18 E1E2   7.61  3.82 0.171    500 negative b_both05 

###a) multi-goal check: is MIN largest in E1E2? (preregistered criterion)
min.check <- bind_rows(lapply(conditions, function(cond)
  bind_rows(lapply(pair.names, function(pair) {
    m <- mean_by_kind(sens.p[[cond]][[pair]]$data, "MIN")
    data.frame(condition = cond, pair = pair,
               MIN.E1E2 = m$mean[m$kind == "E1E2"],
               MIN.single.max = max(m$mean[m$kind != "E1E2"]),
               E1E2.largest = m$mean[m$kind == "E1E2"] > max(m$mean[m$kind != "E1E2"]))
  }))))
min.check
# condition                pair MIN.E1E2 MIN.single.max E1E2.largest
# 1      main        love_sadness  4.92412       2.783009         TRUE
# 2      main       enjoyment_joy  7.92894       8.054862        FALSE
# 3      main anxiety_frustration  7.38986       7.133978         TRUE
# 4  b_both20        love_sadness  4.95197       2.781180         TRUE
# 5  b_both20       enjoyment_joy  7.99212       8.064165        FALSE
# 6  b_both20 anxiety_frustration  7.36387       7.150320         TRUE
# 7  b_both05        love_sadness  4.85564       2.793958         TRUE
# 8  b_both05       enjoyment_joy  7.81164       8.061259        FALSE
# 9  b_both05 anxiety_frustration  7.61484       7.097722         TRUE

###d) positive correlations
cor.blends <- bind_rows(lapply(conditions, function(cond) bind_rows(
  mutate(cor_by_kind(sens.p[[cond]]$enjoyment_joy$data), cell = "positive", condition = cond),
  mutate(cor_by_kind(sens.p[[cond]]$anxiety_frustration$data), cell = "negative", condition = cond))))
cor.blends
# set     n     r  ci.l  ci.u p     cell condition
# 1  overall 10000 0.998 0.998 0.998 0 positive      main
# 2       E1  4500 0.998 0.998 0.998 0 positive      main
# 3       E2  4500 0.998 0.997 0.998 0 positive      main
# 4     E1E2  1000 0.998 0.998 0.998 0 positive      main
# 5  overall 10000 0.986 0.985 0.986 0 negative      main
# 6       E1  4500 0.987 0.987 0.988 0 negative      main
# 7       E2  4500 0.990 0.989 0.990 0 negative      main
# 8     E1E2  1000 0.989 0.988 0.991 0 negative      main
# 9  overall 10000 0.998 0.998 0.998 0 positive  b_both20
# 10      E1  4000 0.998 0.998 0.998 0 positive  b_both20
# 11      E2  4000 0.997 0.997 0.998 0 positive  b_both20
# 12    E1E2  2000 0.998 0.998 0.998 0 positive  b_both20
# 13 overall 10000 0.986 0.986 0.987 0 negative  b_both20
# 14      E1  4000 0.987 0.987 0.988 0 negative  b_both20
# 15      E2  4000 0.990 0.989 0.991 0 negative  b_both20
# 16    E1E2  2000 0.990 0.989 0.991 0 negative  b_both20
# 17 overall 10000 0.998 0.998 0.998 0 positive  b_both05
# 18      E1  4750 0.998 0.998 0.998 0 positive  b_both05
# 19      E2  4750 0.998 0.997 0.998 0 positive  b_both05
# 20    E1E2   500 0.998 0.998 0.998 0 positive  b_both05
# 21 overall 10000 0.986 0.985 0.986 0 negative  b_both05
# 22      E1  4750 0.988 0.987 0.988 0 negative  b_both05
# 23      E2  4750 0.990 0.989 0.991 0 negative  b_both05
# 24    E1E2   500 0.989 0.987 0.991 0 negative  b_both05

###e) r(positive blend) > r(negative blend), Cohen's q
e.res <- bind_rows(lapply(conditions, function(cond) {
  r.pos <- cor(sens.p[[cond]]$enjoyment_joy$data$stateE1,
               sens.p[[cond]]$enjoyment_joy$data$stateE2)
  r.neg <- cor(sens.p[[cond]]$anxiety_frustration$data$stateE1,
               sens.p[[cond]]$anxiety_frustration$data$stateE2)
  data.frame(condition = cond, r.pos = r.pos, r.neg = r.neg, q = atanh(r.pos) - atanh(r.neg))
}))
e.res
# condition     r.pos     r.neg         q
# 1      main 0.9976859 0.9859252 0.9056267
# 2  b_both20 0.9977114 0.9864881 0.8906357
# 3  b_both05 0.9976816 0.9857942 0.9093742

###f) shared appraisals predict MIN more strongly than all non-shared nodes
#-> only shared APPRAISALS are passed as `shared` 
appraisals <- readRDS("empirical example/variable_groups.rds")$appraisals
shared.app <- lapply(sens.p$main, function(p) intersect(p$shared, appraisals))
shared.app

slope.res <- lapply(setNames(conditions, conditions), function(cond)
  lapply(setNames(pair.names, pair.names), function(pair)
    test_shared_slope(sens.p[[cond]][[pair]], shared = shared.app[[pair]],
                      comparison = "all")))
# --- love / sadness: shared vs. all 22 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Reality overall         22       21 -0.395    1.2525  1.941
# Reality      E1         22       19 -0.764    0.7795  1.463
# Reality      E2         22       18 -0.364    0.7325  2.428
# Reality    E1E2         22       22  0.064    1.8315  3.840
# --- enjoyment / joy: shared vs. all 1 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Pleasantness overall          1        0 -4.619    -4.619 -4.619
# Pleasantness      E1          1        0 -5.289    -5.289 -5.289
# Pleasantness      E2          1        0 -4.147    -4.147 -4.147
# Pleasantness    E1E2          1        0 -5.135    -5.135 -5.135
# Goal.conduciveness overall          1        1  1.094     1.094  1.094
# Goal.conduciveness      E1          1        1  0.168     0.168  0.168
# Goal.conduciveness      E2          1        1  1.896     1.896  1.896
# Goal.conduciveness    E1E2          1        0 -0.162    -0.162 -0.162
# Value overall          1        1  2.036     2.036  2.036
# Value      E1          1        1  1.161     1.161  1.161
# Value      E2          1        1  2.746     2.746  2.746
# Value    E1E2          1        1  1.053     1.053  1.053
# Closeness overall          1        0 -6.068    -6.068 -6.068
# Closeness      E1          1        0 -6.605    -6.605 -6.605
# Closeness      E2          1        0 -5.776    -5.776 -5.776
# Closeness    E1E2          1        0 -6.368    -6.368 -6.368
# Reality overall          1        0 -0.431    -0.431 -0.431
# Reality      E1          1        0 -1.317    -1.317 -1.317
# Reality      E2          1        1  0.279     0.279  0.279
# Reality    E1E2          1        0 -1.739    -1.739 -1.739
# --- anxiety / frustration: shared vs. all 4 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Difficulty overall          4        4  2.418    3.3390  4.299
# Difficulty      E1          4        4  3.080    3.2090  4.322
# Difficulty      E2          4        4  1.429    2.6205  5.033
# Difficulty    E1E2          4        4  2.105    3.0745  4.251
# Challenge overall          4        4  2.408    2.9945  4.404
# Challenge      E1          4        4  2.472    2.7870  4.652
# Challenge      E2          4        4  2.062    3.0475  4.180
# Challenge    E1E2          4        4  1.034    2.0290  4.105
# Reality overall          4        4  0.695    1.7280  3.071
# Reality      E1          4        4  1.369    2.0680  3.457
# Reality      E2          4        3 -0.447    1.0075  3.773
# Reality    E1E2          4        2 -0.796    0.5810  1.994
# --- love / sadness: shared vs. all 22 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Reality overall         22       21 -0.411    1.2625  2.263
# Reality      E1         22       19 -0.779    0.7890  1.476
# Reality      E2         22       18 -0.424    0.7580  2.459
# Reality    E1E2         22       22  0.161    1.8140  3.933
# --- enjoyment / joy: shared vs. all 1 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Pleasantness overall          1        0 -4.642    -4.642 -4.642
# Pleasantness      E1          1        0 -5.341    -5.341 -5.341
# Pleasantness      E2          1        0 -3.995    -3.995 -3.995
# Pleasantness    E1E2          1        0 -5.256    -5.256 -5.256
# Goal.conduciveness overall          1        1  1.087     1.087  1.087
# Goal.conduciveness      E1          1        1  0.195     0.195  0.195
# Goal.conduciveness      E2          1        1  2.111     2.111  2.111
# Goal.conduciveness    E1E2          1        0 -0.047    -0.047 -0.047
# Value overall          1        1  2.015     2.015  2.015
# Value      E1          1        1  1.106     1.106  1.106
# Value      E2          1        1  2.876     2.876  2.876
# Value    E1E2          1        1  1.233     1.233  1.233
# Closeness overall          1        0 -6.080    -6.080 -6.080
# Closeness      E1          1        0 -6.591    -6.591 -6.591
# Closeness      E2          1        0 -5.672    -5.672 -5.672
# Closeness    E1E2          1        0 -6.573    -6.573 -6.573
# Reality overall          1        0 -0.532    -0.532 -0.532
# Reality      E1          1        0 -1.302    -1.302 -1.302
# Reality      E2          1        1  0.296     0.296  0.296
# Reality    E1E2          1        0 -1.682    -1.682 -1.682
# --- anxiety / frustration: shared vs. all 4 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Difficulty overall          4        4  2.462    3.3255  4.345
# Difficulty      E1          4        4  3.016    3.3690  4.355
# Difficulty      E2          4        4  1.530    2.5520  5.046
# Difficulty    E1E2          4        4  2.107    3.2285  4.062
# Challenge overall          4        4  2.293    2.8920  4.231
# Challenge      E1          4        4  2.491    2.7645  4.599
# Challenge      E2          4        4  2.052    2.8930  4.075
# Challenge    E1E2          4        4  1.116    2.1995  3.883
# Reality overall          4        4  0.574    1.6165  2.942
# Reality      E1          4        4  1.430    2.0895  3.499
# Reality      E2          4        3 -0.355    0.9575  3.689
# Reality    E1E2          4        2 -0.716    0.6335  1.742
# --- love / sadness: shared vs. all 22 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Reality overall         22       21 -0.372    1.2025  1.759
# Reality      E1         22       19 -0.775    0.7795  1.473
# Reality      E2         22       18 -0.400    0.6965  2.409
# Reality    E1E2         22       20 -0.192    1.5615  3.778
# --- enjoyment / joy: shared vs. all 1 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Pleasantness overall          1        0 -4.591    -4.591 -4.591
# Pleasantness      E1          1        0 -5.261    -5.261 -5.261
# Pleasantness      E2          1        0 -4.161    -4.161 -4.161
# Pleasantness    E1E2          1        0 -5.045    -5.045 -5.045
# Goal.conduciveness overall          1        1  1.092     1.092  1.092
# Goal.conduciveness      E1          1        1  0.088     0.088  0.088
# Goal.conduciveness      E2          1        1  1.785     1.785  1.785
# Goal.conduciveness    E1E2          1        1  0.548     0.548  0.548
# Value overall          1        1  2.050     2.050  2.050
# Value      E1          1        1  1.139     1.139  1.139
# Value      E2          1        1  2.702     2.702  2.702
# Value    E1E2          1        1  1.247     1.247  1.247
# Closeness overall          1        0 -6.030    -6.030 -6.030
# Closeness      E1          1        0 -6.640    -6.640 -6.640
# Closeness      E2          1        0 -5.674    -5.674 -5.674
# Closeness    E1E2          1        0 -6.603    -6.603 -6.603
# Reality overall          1        0 -0.410    -0.410 -0.410
# Reality      E1          1        0 -1.335    -1.335 -1.335
# Reality      E2          1        1  0.183     0.183  0.183
# Reality    E1E2          1        0 -1.483    -1.483 -1.483
# --- anxiety / frustration: shared vs. all 4 non-shared nodes ---
#   shared     set n.ordinary n.dB.pos dB.min dB.median dB.max
# Difficulty overall          4        4  2.429    3.3210  4.295
# Difficulty      E1          4        4  3.101    3.2280  4.329
# Difficulty      E2          4        4  1.369    2.5405  5.035
# Difficulty    E1E2          4        4  2.321    3.1885  4.184
# Challenge overall          4        4  2.500    3.0540  4.429
# Challenge      E1          4        4  2.526    2.8200  4.734
# Challenge      E2          4        4  2.081    3.0100  4.193
# Challenge    E1E2          4        4  1.041    1.8410  4.104
# Reality overall          4        4  0.759    1.7610  3.097
# Reality      E1          4        4  1.329    2.0475  3.417
# Reality      E2          4        3 -0.439    1.0210  3.760
# Reality    E1E2          4        2 -1.020    0.1165  1.758

##################################################
##################################################
#Summary table (cf. Table 5, empirical example columns)
##################################################
##################################################

fmt <- function(m, sd) sprintf("%.2f (%.2f)", m, sd)

fmt_f <- function(s) {
  o <- attr(s, "summary")
  o <- o[o$set == "overall", ]
  paste(sprintf("%s: median dB = %.2f [%.2f, %.2f], %d/%d > 0",
                o$shared, o$dB.median, o$dB.min, o$dB.max, o$n.dB.pos, o$n.ordinary),
        collapse = "; ")
}

fmt_min <- function(d) {
  m <- mean_by_kind(d, "MIN")
  paste(sprintf("%s: %s", m$kind, fmt(m$mean, m$sd)), collapse = "; ")
}

table.sens <- bind_rows(lapply(conditions, function(cond) {
  p  <- sens.p[[cond]]
  ls <- attr(lshape.mixed[[cond]], "lshape")
  e  <- e.res[e.res$condition == cond, ]
  data.frame(
    condition = cond,
    phenomenon = c("A", "B", "C", "D", "E", "F"),
    mixed = c(fmt_min(p$love_sadness$data),
              sprintf("r = %.3f", cor(p$love_sadness$data$stateE1, p$love_sadness$data$stateE2)),
              sprintf("E1 arm: B = %.2f; E2 arm: B = %.2f", ls$estimate[1], ls$estimate[2]),
              "-", "-",
              fmt_f(slope.res[[cond]]$love_sadness)),
    positive = c(fmt_min(p$enjoyment_joy$data), "-", "-",
                 sprintf("r = %.3f", e$r.pos),
                 sprintf("r = %.3f vs. %.3f, q = %.2f", e$r.pos, e$r.neg, e$q),
                 fmt_f(slope.res[[cond]]$enjoyment_joy)),
    negative = c(fmt_min(p$anxiety_frustration$data), "-", "-",
                 sprintf("r = %.3f", e$r.neg), "-",
                 fmt_f(slope.res[[cond]]$anxiety_frustration))
  )
}))
table.sens
write.csv(table.sens, file.path(out.dir, "table_sensitivity_empirical_example.csv"),
          row.names = FALSE)

##################################################
##################################################
#Figures
##################################################
##################################################

# L-shape scatter plots for love / sadness under both activation patterns
for (cond in names(sens.par)) {
  ggsave(file.path(out.dir, paste0("love_sadness_scatter_lshape_", cond, ".png")),
         plot = lshape.mixed[[cond]], width = 7, height = 6, dpi = 300)
}
