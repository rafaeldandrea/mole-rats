# ΔVitality = 1 / alpha_mutant - 1 / alpha_resident.
# Same 47 points in every arm. The resident has vitality 20.
delta_grid = c(20, 50, 70, 80, seq(90, 160, by = 2.5),
               seq(165, 210, by = 5), 225, 250, 280, 320)
p_grid = seq(.05, .5, by = .05)
arms = c('linear', 'exponential', 'matched_exp')
replicates = c(linear = 5000L, exponential = 1000L, matched_exp = 1000L)
groups = c(linear = 6L, exponential = 3L, matched_exp = 3L)
# Last condition is a diagnostic with identical mortality for the two alleles.
# Keep it out of the vitality curve. It uses the same age reset as the invasions.
conditions = expand.grid(p0 = p_grid, delta = c(delta_grid, NA_real_),
                         KEEP.OUT.ATTRS = FALSE)
conditions$neutral = is.na(conditions$delta)
conditions$alpha_mutant = ifelse(conditions$neutral, .05, 1 / (20 + conditions$delta))
conditions$beta_mutant = ifelse(conditions$neutral, .15, 1.2)
stopifnot(length(delta_grid) == 47, all(diff(delta_grid) > 0))
offsets = c(0, head(cumsum(replicates * nrow(conditions)), -1))
names(offsets) = arms

# Split replicates inside each cell, so every job samples the complete curve.
Batch = \(arm, group, check = FALSE){
  stopifnot(arm %in% arms, group %in% seq_len(groups[[arm]]))
  n = replicates[[arm]]
  idx = seq.int(group, n, by = groups[[arm]])
  cells = seq_len(nrow(conditions))
  if(check){
    idx = idx[1:2]
    cells = which(conditions$p0 == .05 &
                  (conditions$delta %in% c(20, 110, 140, 175, 320) | conditions$neutral))
  }
  # Different seed for every arm, vitality, frequency and replicate.
  j = rep(cells, times = length(idx))
  trial = rep(idx, each = length(cells))
  id = offsets[[arm]] + (j - 1L) * n + trial
  parm = Parameters(arm)
  ans = data.frame(
    ID = as.integer(id), arm = arm, model = parm$model, replicate = trial,
    seed = as.integer(10000000 + id), conditions[j, ],
    alpha_resident = .05, beta_resident = .15, interval = .2,
    burnin = 10, maxtime = if(check) 12 else 1000,
    density_dependence = parm$density_dependence, fecundity = parm$fecundity,
    row.names = NULL
  )
  stopifnot(!anyDuplicated(ans$seed))
  ans
}
