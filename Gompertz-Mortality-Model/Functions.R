# Gompertz mortality model. Base R, one diploid locus, complete mutant dominance.
# Fixed initial age counts from the original K = 100 initializer.
# Keeping these counts independent of the calibrated rates preserves time zero.
initial_age = rep(0:4, c(65, 23, 8, 3, 1))

# Fecundity is annual per queen (linear) or per female (exponential).
# Only the last three rows can be used for an invasion.
settings = data.frame(
  arm = c('A_linear', 'A_exponential', 'linear', 'exponential', 'matched_exp'),
  model = c('linear', 'exponential', 'linear', 'exponential', 'exponential'),
  density_dependence = c(.01, .01, .00561, .00495, .00564),
  fecundity = c(100, 2, 99, 1.98, 1.785),
  legacy = c(TRUE, TRUE, FALSE, FALSE, FALSE)
)

Parameters = \(arm){
  i = match(arm, settings$arm)
  stopifnot(length(i) == 1L, !is.na(i))
  as.list(settings[i, ])
}

# Conditional probability over [age, age + interval) at constant N.
Mortality = \(age, N, alpha, beta, density_dependence, interval = .2){
  duration = ifelse(beta == 0, interval, expm1(beta * interval) / beta)
  -expm1(-(density_dependence * N * interval + alpha * exp(beta * age) * duration))
}

# Historical approximation, used only to reconstruct the resident targets.
LegacyRisk = \(age, N, interval){
  interval * (1 - exp(-.01 * N) *
    exp(-.05 / .15 * exp(.15 * (age + interval)) * (exp(.15) - 1)))
}

# Sex codes 1, 2 and 3 denote female, male and reigning queen.
# A queen is chosen from all surviving females, with no age restriction.
RunPopulation = \(
  seed, parms, delta, p0, neutral = FALSE, census_only = FALSE,
  maxtime = 1000, keep_queens = TRUE, keep_final = FALSE
){
  legacy = parms$legacy
  if(legacy && !census_only) stop('Historical mortality is for calibration only.')
  set.seed(seed)
  dt = .2
  burnin_step = 50L
  steps = if(census_only) burnin_step else as.integer(round(maxtime / dt))
  stopifnot(steps >= burnin_step)
  linear = parms$model == 'linear'
  dd = parms$density_dependence
  lambda = dt * parms$fecundity
  alpha_m = if(neutral) .05 else 1 / (20 + delta)
  beta_m = if(neutral) .15 else 1.2

  age = initial_age
  N = length(age)
  sex = rep(1:2, length.out = N)
  a1 = a2 = rep.int(1L, N)
  id = seq_len(N)
  last = N
  episodes = 0L
  q = integer()
  log_queens = linear && keep_queens && !census_only
  if(log_queens){
    queens = matrix(NA_real_, 32, 11, dimnames = list(NULL, c(
      'queen_episode_ID', 'queen_individual_ID', 'queen_start_time',
      'queen_start_age', 'queen_start_allele1', 'queen_start_allele2',
      'queen_end_time', 'queen_death_observed', 'queen_lifetime_offspring',
      'reset_at_invasion', 'offspring_after_invasion'
    )))
  }
  if(linear){
    q = 2L * sample.int(N / 2L, 1L) - 1L
    sex[q] = 3L
    episodes = 1L
    if(log_queens) queens[1, ] = c(1, q, 0, age[q], 1, 1, NA, 0, 0, 0, 0)
  }

  N_pre = age_pre = p_realized = NA_real_
  post_steps = sum_N = sum_age = 0
  reason = 'maxtime'
  for(step in seq_len(steps)){
    time = step * dt
    if(legacy){
      risk = LegacyRisk(age, N, dt)
    } else {
      mutant = (a1 == 2L | a2 == 2L)
      risk = Mortality(age, N, .05, .15, dd, dt)
      if(any(mutant)) risk[mutant] = Mortality(age[mutant], N, alpha_m, beta_m, dd, dt)
    }
    alive = rbinom(N, 1L, risk) == 0L
    if(log_queens && length(q) && !alive[q]){
      queens[episodes, 7:8] = c(time, 1)
    }
    sex = sex[alive]
    age = age[alive] + dt
    id = id[alive]
    a1 = a1[alive]
    a2 = a2[alive]
    N = length(age)
    if(linear) q = which(sex == 3L)
    if(!N){
      reason = 'population_extinct'
      break
    }
    # As before, check fixation after deaths and before mating.
    if(step > burnin_step){
      if(all(a1 == 1L) && all(a2 == 1L)){
        reason = 'resident_fixed'
        break
      }
      if(all(a1 == 2L) && all(a2 == 2L)){
        reason = 'mutant_fixed'
        break
      }
    }

    males = which(sex == 2L)
    if(!length(males) || length(males) == N){
      if(step == burnin_step) stop('No mating possible at invasion for seed ', seed)
      next
    }
    if(linear && !length(q)){
      females = which(sex == 1L)
      q = females[sample.int(length(females), 1L)]
      sex[q] = 3L
      episodes = episodes + 1L
      if(log_queens){
        if(episodes > nrow(queens)) queens = rbind(queens, queens * NA_real_)
        queens[episodes, ] = c(episodes, id[q], time, age[q], a1[q], a2[q], NA, 0, 0, 0, 0)
      }
    }
    mothers = if(linear) q else which(sex == 1L)
    fathers = males[sample.int(length(males), length(mothers), replace = !linear)]
    k = rpois(length(mothers), lambda)
    B = sum(k)
    if(log_queens){
      queens[episodes, 9] = queens[episodes, 9] + B
      if(step > burnin_step) queens[episodes, 11] = queens[episodes, 11] + B
    }
    if(B){
      # One mate per mother per step. All her offspring share the same father.
      dam = rep.int(mothers, k)
      sire = rep.int(fathers, k)
      sex = c(sex, sample.int(2L, B, replace = TRUE))
      maternal = a1[dam]
      paternal = a1[sire]
      take = sample.int(2L, B, replace = TRUE) == 2L
      maternal[take] = a2[dam[take]]
      take = sample.int(2L, B, replace = TRUE) == 2L
      paternal[take] = a2[sire[take]]
      a1 = c(a1, maternal)
      a2 = c(a2, paternal)
      age = c(age, numeric(B))
      id = c(id, last + seq_len(B))
      last = last + B
      N = N + B
    }
    if(step == burnin_step){
      if(census_only) return(list(age = age, sex = sex))
      N_pre = N
      age_pre = mean(age)
      pick = sample.int(N, round(p0 * N))
      p_realized = length(pick) / N
      if(log_queens && q %in% pick) queens[episodes, 10] = 1
      # Retain sex and queen status and reset the selected individuals to age zero.
      age[pick] = 0
      a1[pick] = 2L
      a2[pick] = 2L
    } else if(step > burnin_step){
      post_steps = post_steps + 1L
      sum_N = sum_N + N
      sum_age = sum_age + mean(age)
    }
    if(N >= 1000L){
      reason = 'population_exceeded_limit'
      break
    }
  }

  if(census_only) stop('Resident census unavailable for seed ', seed)
  if(log_queens){
    queens = queens[seq_len(episodes), , drop = FALSE]
    if(is.na(queens[episodes, 7])) queens[episodes, 7] = time
  }
  list(
    result = c(N_pre = N_pre, age_pre = age_pre, p_realized = p_realized,
               post_steps = post_steps,
               N_post = if(post_steps) sum_N / post_steps else NA_real_,
               age_post = if(post_steps) sum_age / post_steps else NA_real_,
               time = time, N_final = N, n11 = sum(a1 == 1L & a2 == 1L),
               n12 = sum(a1 != a2), n22 = sum(a1 == 2L & a2 == 2L),
               mutant_copies = sum(a1 == 2L) + sum(a2 == 2L)),
    stop_reason = reason,
    queens = if(log_queens) queens else NULL,
    final = if(keep_final) data.frame(individual_ID=id, age=age, sex=c('F','M','Q')[sex],
                                     allele1=a1, allele2=a2) else NULL
  )
}
