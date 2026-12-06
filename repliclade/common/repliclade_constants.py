EVOL_MODELS = ["kimura", "jukescantor", "felsenstein", "hasegawa"]

# Duplication / extinction rates as multiples of the substitution rate mu
# (events per lineage per generation = rho * mu).  Empirically gene families
# gain/lose copies at ~0.001-0.01 events per gene per Myr (Hahn et al. 2005,
# Genome Research 15:1153; Lynch & Conery 2000, Science 290:1151) while a site
# substitutes at ~0.002 per Myr in mammals, i.e. rho of order 1.  Equal rates
# keep family size stable in expectation, the usual birth-death assumption
# (De Bie et al. 2006, Bioinformatics 22:1269).
DEFAULT_RHO_DUP = 1.0
DEFAULT_RHO_EXT = 1.0

# Real families are only studied when they have several members, so the
# simulator re-runs until at least this many genes survive (rejection sampling:
# the simulated process is conditioned on the observed family size).  Three is the
# smallest family with a non-trivial unrooted topology question.
MIN_EXTANT = 3

# Default substitution rate (per site per generation) used to turn the
# population-genetic parameter theta = 4*Ne*mu into an effective population size.
# Real per-generation rates are much smaller (about 1.2e-8 per base pair in humans;
# Kong et al. 2012, Nature 488:471), so 1e-5 compresses time ~1000-fold.  That is
# harmless because the duplication and loss rates are tied to mu (RHO_* above) and
# only ratios matter, but it means "generations" here are not real generations.
DEFAULT_MU = 1e-5
THETA_METHODS = ["watterson", "faywu"]

# Among-site rate variation offered by default at the prompt.  Estimates of the
# gamma shape for protein-coding genes are typically 0.2-1 (see Yang 1996,
# Trends in Ecology & Evolution 11:367-372); smaller means stronger variation.
DEFAULT_ALPHA = 0.5
DEFAULT_PINVAR = 0.0
