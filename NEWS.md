# L0glm 0.2.0.9009

* When ordinary local moves stall, eligible single-response fits now score
  simultaneous two-predictor exchanges. The best positive proposal must
  improve the fitted objective after refitting. The default shortlist contains
  up to 32 incoming predictors. Set `control.local = list(pair.width = 0L)`
  to disable this step.
* The sparse workspace estimator uses the package's existing Eigen header
  to avoid a spurious GCC diagnostic when permuting a sparse Gram matrix.

# L0glm 0.2.0.9008

* With two valid temporal difference orders, `temporalDispersion()` now
  solves the lag-one moment equations directly. This avoids small differences
  between QR implementations propagating into sparse peak selection.
  The nonnegative endpoint constraints and the fit to three or more orders
  are unchanged.

# L0glm 0.2.0.9007

* Fitting scopes use native BLAS and OpenMP thread control, removing the
  `RhpcBLASctl` dependency. The caller's thread limits are restored on exit.
  `l0glmThreads()` exposes the same control for callers coordinating parallel
  operations across fits.

# L0glm 0.2.0.9006

* Use direct Eigen implementations for Cholesky, QR, CG and LSCG, with
  zero-copy inputs at the dense LSCG interface.

# L0glm 0.2.0.9004

* Statistical fitting, tuning, screening and generic simulation remain in L0glm.
* Sparse matrix factorization, PSF estimation, blind deconvolution and the experimental chromatogram windows are provided by logconNMF.
* GCMSprime provides chromatogram files, deconvolution workflows, spectral libraries and reports.
* Shared native likelihood and conditional background interfaces preserve the fitting engines across packages.
* Coupled Poisson backgrounds recognize stationary starts before another
  Newton solve; ordinary conditional initialization retains its existing updates.
  Shared scalar kernels provide density-free derivatives without changing
  absolute likelihoods or information criteria.

