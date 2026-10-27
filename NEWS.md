# mDLNM 0.2.0
* Gaussian outcomes are now supported by `SIaceDLNM`, `SIdrfDLNM`,
  `aceDLNMadditive`, and `drfDLNMadditive` with argument `family = "gaussian"`.
* The default is `family = "nb"`, which models count outcomes using a
  negative binomial distribution.

# mDLNM 0.2.1
* Support `smooth = NULL`.
* Add `SLdata()` and `SuperLearner()` for mean-based super learner using both
  least-squares and Poisson losses, each with approximate jackknife confidence intervals. 
* Add `AICdata()` and `AICaverage()` for two or more candidate models, with
  jackknife and conventional model-averaging confidence intervals.