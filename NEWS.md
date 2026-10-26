# mDLNM 0.2.0
* Gaussian outcomes are now supported by `SIaceDLNM`, `SIdrfDLNM`,
  `aceDLNMadditive`, and `drfDLNMadditive` with argument `family = "gaussian"`.
* The default is `family = "nb"`, which models count outcomes using a
  negative binomial distribution.

# mDLNM 0.2.1
* Support `smooth = NULL`.