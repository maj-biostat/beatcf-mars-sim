## ---------------------------------------------------------------
## Fit a cumulative logistic (proportional-odds) model with a
## spline-in-time main effect and treatment x time interaction,
## using data.table for prep and cmdstanr for fitting.
## ---------------------------------------------------------------

library(data.table)
library(splines)
library(cmdstanr)

## ---- 1. Read and prep data --------------------------------------------

dt <- fread("data.csv")

# Reference level = soc, as specified
dt[, trt := factor(trt, levels = c("soc", "dis", "def"))]
stopifnot(!anyNA(dt$trt))   # catches unexpected treatment labels

# Map the ordinal `state` values (whatever they are, e.g. 1..11 or 0..10)
# to consecutive integers 1..K, preserving order, since Stan's
# ordered_logistic requires a 1-indexed outcome with no gaps.
state_levels <- sort(unique(dt$state))
K <- length(state_levels)
dt[, y := match(state, state_levels)]

cat(sprintf("K = %d ordinal categories, mapped from raw state values: %s\n",
            K, paste(state_levels, collapse = ", ")))

## ---- 2. Build the flexible time basis ----------------------------------
## Natural cubic spline in `day`. df_time controls flexibility - raise it
## if the treatment trajectories look under-fit, but note each additional
## df adds 2 more interaction coefficients (dis + def).
df_time <- 4

time_basis <- ns(dt$day, df = df_time, Boundary.knots = range(dt$day))

# Save the basis attributes now - you need these exact knots to build a
# consistent basis for prediction / plotting later (e.g. via predict()).
spline_knots          <- attr(time_basis, "knots")
spline_boundary_knots <- attr(time_basis, "Boundary.knots")
saveRDS(list(knots = spline_knots, boundary_knots = spline_boundary_knots,
             df = df_time),
        file = "time_spline_attrs.rds")

## ---- 3. Build the design matrix: time spline + treatment x time --------

dis_ind <- as.numeric(dt$trt == "dis")
def_ind <- as.numeric(dt$trt == "def")

X_time <- time_basis
X_dis  <- time_basis * dis_ind   # zero rows for non-dis observations
X_def  <- time_basis * def_ind   # zero rows for non-def observations

colnames(X_time) <- paste0("time_b", seq_len(df_time))
colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(df_time))
colnames(X_def)  <- paste0("def_x_time_b", seq_len(df_time))

X <- cbind(X_time, X_dis, X_def)
# No intercept column: the cutpoints in the Stan model absorb the
# proportional-odds intercept, so an intercept column in X would be
# unidentified.

## ---- 4. Assemble the Stan data list ------------------------------------

stan_data <- list(
  N = nrow(dt),
  K = K,
  P = ncol(X),
  X = X,
  y = dt$y
)

## ---- 5. Compile and fit -------------------------------------------------

mod <- cmdstan_model("cumulative_logit_spline.stan")

fit <- mod$sample(
  data            = stan_data,
  seed            = 1,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1000,
  adapt_delta     = 0.9
)

## ---- 6. Basic diagnostics -----------------------------------------------

fit$cmdstan_diagnose()
print(fit$summary(variables = c("beta", "cutpoints")), n = Inf)

## Coefficient names line up with colnames(X) in the same order:
data.table(param = colnames(X)) # beta[1] = colnames(X)[1], etc.
