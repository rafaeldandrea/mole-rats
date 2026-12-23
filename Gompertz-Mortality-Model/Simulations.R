# Requires R >= 4.1; no add-on packages.
# Keep Functions.R and Design.R beside this file.
#
# Examples:
#   Rscript Simulations.R 1 linear check
#   Rscript Simulations.R 1 linear
#   Rscript Simulations.R 1 exponential
#   Rscript Simulations.R 1 matched_exp
#
# Groups: linear 1-6; exponential and matched_exp 1-3 each.
# Run all 12 batches to reproduce the full experiment.
# Optional environment variables:
#   WILLIAMS_OUT      parent output directory (default: results beside script)
#   WILLIAMS_RUN_ID   subdirectory shared across batches (default: Slurm array ID or local)
#   WILLIAMS_CORES    number of local workers (default: Slurm allocation minus
#                    two when available, otherwise up to four on a local machine)
#   WILLIAMS_BACKEND auto (default), fork (macOS/Linux), or socket (any OS)
#                    Use one worker for serial execution; multi-node HPC
#                    runs should distribute batches across separate jobs.

# Locate the companion scripts even when invoked from another working directory.
file_arg = grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir = if(length(file_arg)){
  dirname(normalizePath(sub('^--file=', '', file_arg[1]), mustWork = TRUE))
} else getwd()

args = commandArgs(trailingOnly = TRUE)
usage = paste(
  'Usage: Rscript Simulations.R GROUP ARM [check]',
  '  ARM: linear (groups 1-6), exponential or matched_exp (groups 1-3)',
  '  check: run a small validation batch instead of production simulations',
  sep = '\n')
if(length(args) == 1L && args[1] %in% c('-h', '--help')){
  cat(usage, '\n')
  quit(save = 'no', status = 0L)
}
if(!length(args) %in% 2:3 || (length(args) == 3L && args[3] != 'check')){
  stop(usage, call. = FALSE)
}
if(!grepl('^[0-9]+$', args[1])) stop('Group must be a positive integer.')
group = suppressWarnings(as.integer(args[1]))
arm = args[2]
check = identical(args[3], 'check')
source(file.path(script_dir, 'Functions.R'))
source(file.path(script_dir, 'Design.R'))
if(is.na(group) || !arm %in% arms || !group %in% seq_len(groups[[arm]])){
  stop(usage, call. = FALSE)
}
parm = Parameters(arm)
parameters = Batch(arm, group, check)
prefix = paste0(arm, group)

# Respect a single-node Slurm allocation; otherwise use a conservative local default.
# Other schedulers can set WILLIAMS_CORES to the cores allocated to this job.
PositiveInteger = \(value, label){
  value = suppressWarnings(as.numeric(value))
  if(length(value) != 1L || !is.finite(value) || value < 1 ||
     value > .Machine$integer.max || value != floor(value)){
    stop(label, ' must be a positive integer.')
  }
  as.integer(value)
}
allocated = Sys.getenv('SLURM_CPUS_PER_TASK', unset = '')
if(nzchar(allocated)){
  allocated = PositiveInteger(allocated, 'SLURM_CPUS_PER_TASK')
  default_cores = max(1L, allocated - 2L)
} else if(nzchar(Sys.getenv('SLURM_JOB_ID', unset = ''))){
  allocated = 1L
  default_cores = 1L
} else {
  allocated = NA_integer_
  detected = parallel::detectCores(logical = FALSE)
  default_cores = if(is.na(detected)) 1L else max(1L, min(4L, detected - 1L))
}
cores = PositiveInteger(Sys.getenv('WILLIAMS_CORES', as.character(default_cores)),
                        'WILLIAMS_CORES')
if(!is.na(allocated)) cores = min(cores, allocated)
if(check) cores = min(2L, cores)

backend = match.arg(Sys.getenv('WILLIAMS_BACKEND', 'auto'), c('auto','fork','socket'))
if(backend == 'auto') backend = if(.Platform$OS.type == 'windows') 'socket' else 'fork'
if(cores == 1L) backend = 'serial'
if(backend == 'fork' && .Platform$OS.type == 'windows'){
  stop('Fork workers are unavailable on Windows. Set WILLIAMS_BACKEND=socket.')
}

message(prefix, '   Simulations now = ', nrow(parameters), '   Workers = ', cores,
        '   Backend = ', backend)

# Share one output directory across all batches of a run.
# WILLIAMS_OUT and WILLIAMS_RUN_ID can be set on any OS or scheduler.
base = path.expand(Sys.getenv('WILLIAMS_OUT', file.path(script_dir, 'results')))
run_id = Sys.getenv('WILLIAMS_RUN_ID', unset = '')
if(!nzchar(run_id)) run_id = Sys.getenv('SLURM_ARRAY_JOB_ID', unset = '')
if(!nzchar(run_id)) run_id = 'local'
directory = if(check) tempfile('check_') else file.path(base, run_id)
dir.create(directory, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(directory), file.access(directory,2) == 0)
if(!check){
  message('Results in ', directory)
  suffixes = c('_demography', if(arm == 'linear') '_queen_lifetimes')
  output_paths = file.path(directory, paste0(prefix, suffixes, '.RDS'))
  if(any(file.exists(output_paths))){
    stop('Output already exists for this batch. Choose a new WILLIAMS_RUN_ID ',
         'or move the previous batch files before rerunning.')
  }
}

Store = \(object, suffix){
  path = file.path(directory, paste0(prefix, suffix, '.RDS'))
  tmp = tempfile(tmpdir = directory)
  saveRDS(object, tmp, compress = if(check) FALSE else 'gzip')
  if(!file.rename(tmp, path)) stop('Could not finish writing ', path)
  path
}

if(check){
  for(b in c(0,.15,1.2)){
    q = Mortality(2 + (0:4)/5, 150, .01, b, parm$density_dependence, .2)
    annual = Mortality(2, 150, .01, b, parm$density_dependence, 1)
    stopifnot(abs(prod(1-q) - (1-annual)) < 1e-12)
  }
}

# Return a compact census and one record per queen episode.
RunChunk = \(x){
  out = lapply(seq_len(nrow(x)), \(i){
    RunPopulation(x$seed[i], parm, x$delta[i], x$p0[i], x$neutral[i],
                  maxtime = x$maxtime[i])
  })
  dem = cbind(x, as.data.frame(do.call(rbind, lapply(out, '[[', 'result'))))
  dem$stop_reason = vapply(out, '[[', character(1), 'stop_reason')
  queens = NULL
  if(arm == 'linear'){
    q = lapply(out, '[[', 'queens')
    queens = data.frame(ID = rep(x$ID, vapply(q, nrow, integer(1))), do.call(rbind,q))
  }
  list(pid = Sys.getpid(), dem = dem, queens = queens)
}
# Separate small groups limit the size of each transfer from a worker.
size = if(check) 6L else 1000L
chunks = split(seq_len(nrow(parameters)), ceiling(seq_len(nrow(parameters))/size))
RunBatches = \(chunks){
  if(backend == 'serial'){
    return(lapply(chunks, \(idx) RunChunk(parameters[idx, , drop = FALSE])))
  }
  if(backend == 'fork'){
    return(parallel::mclapply(chunks,
      \(idx) RunChunk(parameters[idx, , drop = FALSE]),
      mc.cores = cores, mc.set.seed = FALSE, mc.preschedule = FALSE))
  }
  # Socket workers run independent R processes on the same machine.
  # Send each worker only its own parameter chunks; do not copy the full grid.
  cl = parallel::makePSOCKcluster(cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, function(path){
    source(file.path(path, 'Functions.R'), local = .GlobalEnv)
    TRUE
  }, script_dir)
  parallel::clusterExport(cl, c('parm', 'arm'), envir = .GlobalEnv)
  x = lapply(chunks, \(idx) parameters[idx, , drop = FALSE])
  # RunPopulation sets its own seed on every trial; scheduling is immaterial.
  parallel::parLapplyLB(cl, x, RunChunk)
}
res = RunBatches(chunks)
failed = which(!vapply(res, is.list, logical(1)) | vapply(res, is.null, logical(1)))
if(length(failed)) stop('Chunk ',failed[1],' failed. ',as.character(res[[failed[1]]]))
dem = do.call(rbind, lapply(res, '[[', 'dem'))
stopifnot(identical(dem$ID, parameters$ID))
if(arm == 'linear'){
  queens = do.call(rbind, lapply(res, '[[', 'queens'))
  queens$queen_death_observed = as.logical(queens$queen_death_observed)
  queens$queen_censored = !queens$queen_death_observed
  queens$reset_at_invasion = as.logical(queens$reset_at_invasion)
  queens$queen_start_phenotype = ifelse(
    queens$queen_start_allele1 == 2L | queens$queen_start_allele2 == 2L, 'mutant','resident')
  qfile = Store(queens, '_queen_lifetimes')
}
outfile = Store(dem, '_demography')
print(table(dem$stop_reason))
if(check){
  if(backend != 'serial') stopifnot(all(vapply(res, '[[', integer(1), 'pid') != Sys.getpid()))
  stopifnot(all(is.finite(dem$age_pre)), all(dem$N_pre > 0),
            all(dem$p_realized > 0), identical(dem, readRDS(outfile)))
  if(arm == 'linear') stopifnot(identical(queens, readRDS(qfile)))
  message('Worker check passed')
}
