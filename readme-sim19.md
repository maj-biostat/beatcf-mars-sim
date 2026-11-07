# Summary



assumes a markov based dgp

symptom state modelled from start of exacerbation (onset) with symptoms assumed to deteriorate 

randomisation occurs l_spec$rand_days (e.g. on day 4, 5, 6) into the exacerbation

## intervention

### soc

assumes given abx at time of randomisation.
deterioration slows and there is a progressive improvement in symptom
assumes 14 days of abx

### dis

assumes given abx at time of randomisation.
as per soc, deterioration slows and there is a progressive improvement in symptom
assumes 7 days of abx

after stopping abx, the progression can be aligned with soc (i.e. assuming the infx cleared) 
or there might be a progressive return to deteriorating symptoms from the time that the abx stopped

### def

after rand, assumes we hold off for l_spec$strat_def_day days (no functionality to inspect state at this time)
i.e. transition is just based on timing

given no abx, deterioration continues until we start abx
after that recover can either track the same way that it occurred on soc or
recovery can be configured to be slower than what happened for soc

## model

While dgp is markov, model assumes

1. non-linear time trend (spline)
2. indep treatment by non-linear time trend interaction for both trt arms
3. random intercept (compound symmetry)

The approach loses the transition matrices and targets the marginal prob of being in a state directly.

Does not require previous days state in design matrix.

For now, assume data collected on day c(0, 3, 6, 9, 12, 15, 18, 21, 24, 27) 
but am yet to run the simulations to evaluate power under this set of obs




