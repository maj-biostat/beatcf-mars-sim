# sim20 

## Model approach.

Each observation is ordinal, with a patient-specific intercept:

y_it | u_i \sim OrderedLogistic(\eta_c(it) + u_i, cuts), with 

u_i \sim N(0, \sigma) random intercept to deal with repeat measure

\eta_c = X_c \times b depends only on the cell c, meaning the (arm, day) combination. 
Stan previously sampled all 600 u_i along with b, cuts and \sigma

The model can be speeded up by integrating out the u_i

For one pt, the like with the intercept removed is

L_i = \int [ \prod_t P(y_it | \eta_c(it) + u) ] · N(u; 0, \sigma^2) du

We use Gauss–Hermite quadrature to replace the integral with a weighted sum over Q fixed points. 
These are the nodes z_q and weights w_q for a standard normal, and the weights sum to 1:

L_i ≈ \sim_q w_q · \prod_t P(y_it | \eta_c(it) + \sigma·z_q)

On th log scale this becomes

log L_i = log_sum_exp over q of [ log w_q + S_iq ], where S_iq = \sum_t log P(y_it | \eta_c(it) + \sigma·z_q)

which can be seen in the model section of sim20-v02.stan as:

target += log_sum_exp(S[i] + log_w);

The posterior of b, cuts and \sigma is the same as before, up to quadrature error. 
The speed increase comes from no longer sampling the nuisance parameters.


## Data Aggregation

The log-probability of an observation depends on: its level k, its cell c, and the node q.
So there are only C * K * Q distinct values (currently 28 * 11 * 7 ≈ 2,200), vs 
6,000 rows * Q. We compute that table once per gradient, as LP.
Each pts S_iq is then the sum of the table entries their observations point to. 
Writing that as a matrix product, S = A %*% LP, where row i of A says which 
table rows patient i uses and how often.






