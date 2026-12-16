args <- commandArgs(trailingOnly = TRUE)
n       <- as.integer(args[1])
r1      <- as.integer(args[2])
r2      <- as.integer(args[3])
outfile <- args[4]

source("MHRM-Simulation.R")
run.sim(n = n, reps = r1:r2, outfile = outfile)
