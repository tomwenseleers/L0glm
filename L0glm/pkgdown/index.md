# L0glm


<div class="l0-hero">
<div class="l0-hero-copy">
<p class="l0-eyebrow">SPARSE REGRESSION · GENERALIZED LINEAR MODELS</p>
<h1>Fast variable selection.<br><span>Parsimonious models.</span></h1>
<p class="l0-lead">Fast L<sub>0</sub> and grouped L<sub>0</sub> regression to approximate best subset and best subset of groups selection. Accurate effects, cleaner supports, and one interface from ordinary GLMs to negative binomial, multinomial and survival models.</p>
<div class="l0-actions"><a class="btn btn-primary" href="articles/L0glm.html">Get started <span aria-hidden="true">↗</span></a><a class="btn btn-outline-light" href="articles/performance.html">Explore the benchmarks</a></div>
<p class="l0-hero-note">R · Dense & sparse designs · Single & multiple responses</p>
</div>
<img class="l0-hero-logo" src="logo-dark.svg" alt="L0glm: selected coefficient rows across response channels inside a navy hexagon" width="240" height="280">
</div>

<div class="l0-stat-grid">
<a href="articles/high-dimensional.html"><strong>1 million</strong><span>predictors in a high dimensional example</span></a>
<!-- BEGIN speed-stat -->
<a href="articles/performance.html#one-million-predictor-example"><strong>78× faster</strong><span>than five-fold-CV LASSO in that example</span></a>
<!-- END speed-stat -->
<!-- BEGIN multi-stat -->
<a href="articles/performance.html#multichannel-deconvolution"><strong>944 / 1000</strong><span>peaks recovered in simulated GC/MS deconvolution and <b>70× faster</b> than GIC-tuned relaxed group LASSO</span></a>
<!-- END multi-stat -->
</div>


L0glm selects predictors and estimates their effects in a generalized linear
model. For one response it selects individual coefficients. For multiple
responses, grouped selection identifies a common set of predictor rows and
estimates a separate coefficient for each outcome.


## Sparse learning across a wide range of models

L0glm combines adaptive ridge with iteratively reweighted least squares, fast
linear solvers and objective-based local support refinement. Small effects drop out; strong
effects retain their magnitude. A shrinking active set concentrates computation
where it matters, producing sparse models with excellent support recovery.

<div class="l0-feature-grid">
<div><span class="l0-feature-number">01 / MODELS</span><h3>One fitting interface</h3><p>Gaussian, Poisson, binomial, Gamma and inverse Gaussian GLMs; negative binomial with estimated shape; joint multinomial regression; and Cox proportional hazards.</p></div>
<div><span class="l0-feature-number">02 / SCALE</span><h3>Built for sparse signals</h3><p>Dense or sparse matrices, tall or wide systems, grouped multichannel selection, and compiled OpenMP SIS/ISIS screening for ultrahigh dimensions.</p></div>
<div><span class="l0-feature-number">03 / CONTROL</span><h3>Fit the model you need</h3><p>Observation weights, offsets, nonnegative coefficients, unpenalized terms, normalization and original-scale estimates. Native OpenMP accelerates both multichannel fits and screening.</p></div>
<div><span class="l0-feature-number">04 / SELECTION</span><h3>Choose your workflow</h3><p>Start with a fast GIC preset, tune an information criterion, or use cross-validation with minimum-deviance and one-standard-error models. Compare methods with <code>sparseGLM()</code>.</p></div>
<div><span class="l0-feature-number">05 / LARGE FILES</span><h3>Out-of-core &amp; GWAS ready</h3><p>Screen and fit <a href="articles/file-backed.html">file-backed designs larger than RAM</a> using <code>bigmemory</code>, HDF5 single-cell assays and packed PLINK genotypes (e.g., an 80 GB, 10,000 × 1,000,000 matrix in 249 s).</p></div>
<div><span class="l0-feature-number">06 / INFERENCE &amp; INTERACTIONS</span><h3>Uncertainty &amp; higher-order terms</h3><p>Obtain <a href="articles/inference.html">posterior, conditional or bootstrap standard errors</a> and posterior draws via <code>simulate(fit)</code>, plus <a href="articles/interactions.html">staged pairwise and three-way interactions</a>.</p></div>
</div>

## Installation

### Windows x64 with R 4.5 or 4.6

**No Rtools required.** In a fresh R session, paste this block into the console. R selects the matching Windows binaries and installs the dependencies from CRAN.

```r
install.packages(
  "L0glm",
  repos = c("https://tomwenseleers.github.io/L0glm",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(L0glm)
```

In later sessions, just run `library(L0glm)`.

If you already have the dependencies, you can also download L0glm 0.2.0.9009 for manual installation. Choose the ZIP that matches your R version.

[R 4.5.x ZIP](https://raw.githubusercontent.com/tomwenseleers/L0glm/master/docs/bin/windows/contrib/4.5/L0glm_0.2.0.9009.zip) · [R 4.6.x ZIP](https://raw.githubusercontent.com/tomwenseleers/L0glm/master/docs/bin/windows/contrib/4.6/L0glm_0.2.0.9009.zip)

### Building from source

Use this option on macOS or Linux with the R build tools installed, or to compile the development version on Windows. Windows source builds require [Rtools](https://cran.r-project.org/bin/windows/Rtools/) (Rtools45 for R 4.5 and 4.6).

```r
install.packages("remotes")
remotes::install_github("tomwenseleers/L0glm", subdir = "L0glm")
```

## Fit a sparse model

<!-- BEGIN million-intro -->
This Gaussian simulation has **one million predictors**, 1,000 observations and 60 nonzero effects. One default L0glm call takes **2.65 seconds** and recovers **46 true effects with no false positives**.
<!-- END million-intro -->

```r
library(L0glm)
set.seed(123)
n <- 1000L
p <- 1000000L
X <- matrix(rnorm(n*p), n, p)
active <- sample.int(p, 60L)
beta <- numeric(p)
beta[active] <- runif(60L, -.8, .8)
set.seed(1)
y <- as.numeric(X[, active] %*% beta[active]) + rnorm(n)

system.time(fit <- l0glmFit(X, y, family=gaussian()))
l0glmMetrics(fit, beta_true=beta)[
  c("gic", "TP", "FP", "FN", "TN", "F1_score", "MCC")]
```

<!-- BEGIN readme-million-comparison -->
| Method | Selection | Seconds | GIC | TP | FP | F1 | MCC |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| **L0glm + ISIS** | **GIC preset** | **2.65** | **4195** | **46** | **0** | **0.868** | **0.876** |
| LASSO | 5-fold CV | 205.98 | 14106 | 42 | 373 | 0.177 | 0.266 |
| Relaxed LASSO | 5-fold CV | 188.73 | 4475 | 31 | 1 | 0.674 | 0.707 |
<!-- END readme-million-comparison -->

See the [detailed benchmarks](articles/performance.html#one-million-predictor-example)
for timings and recovery comparisons with LASSO, BIC-tuned LASSO, and relaxed LASSO.

The recovered coefficients are close to their true values.

<img src="million-coefficients.png" alt="Recovered versus true effects in the million-predictor example." width="100%">

The dense design occupies about 8 GB. See the
[SIS/ISIS tutorial](articles/high-dimensional.html) and the
[file-backed example](articles/file-backed.html) for designs larger than RAM.
The [getting-started guide](articles/L0glm.html) explains prediction and tuning.

## Application: sparse deconvolution

In **GC/MS analysis**, overlapping chromatographic peaks have distinct mass
spectra. Recovering their peak times and spectra together is a natural application
of grouped L₀ regression. This Poisson simulation has **10,000 observations,
10,000 candidate peak locations, 1,000 true peaks and 226 mass channels**.

By regressing the observed signal on a design matrix consisting of shifted
copies of the peak-shape function (the point spread function), L0glm recovers
the underlying peaks and their mass spectra.

<!-- BEGIN multi-speed -->
L0glm recovers **944 of 1,000 true peaks with 11 false positives** in **13.01 seconds**. In this benchmark it is **18.8× faster than GIC-tuned group LASSO** and **246× faster than relaxed group LASSO tuned by five-fold CV**.
<!-- END multi-speed -->
<!-- BEGIN multi-spectral -->
Among correctly located peaks, the recovered mass spectra have a within-row F1 of **0.912** and MCC of **0.869**.
<!-- END multi-spectral -->
A direct `l0glmFit()` call uses `lambda="gic"` and four cores.
The competing methods select lambda from a ten-value grid using GIC or
five-fold cross-validation.

```r
multi <- simul(method=4L, n=10000L, p=10000L,  # Poisson multichannel GC/MS simulation
  n_nonzero=1000L, seed=2L)
fit_multi <- l0glmFit(multi$X, multi$y, family=poisson("identity"),
  lambda="gic", nonnegative=TRUE, ncores=4L)
```

<!-- BEGIN multi-home -->
| Method | Selection | Seconds | GIC | TP | FP | F1 | MCC |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| L0glm | GIC preset | 13.01 | 5606331 | 944 | 11 | 0.966 | 0.962 |
| Group LASSO | GIC path | 244.87 | 7413616 | 980 | 860 | 0.690 | 0.685 |
| Relaxed group LASSO | GIC path | 906.34 | 6138687 | 909 | 309 | 0.820 | 0.802 |
| Group LASSO | 5-fold CV | 813.42 | 9639345 | 998 | 4242 | 0.320 | 0.316 |
| Relaxed group LASSO | 5-fold CV | 3199.62 | 6198648 | 962 | 502 | 0.781 | 0.769 |
<!-- END multi-home -->

![Multichannel GC/MS peak recovery: observed data, ground truth, L0glm and relaxed group LASSO, retaining all 226 channels. Cyan lines mark true positives, red false positives and magenta false negatives.](deconvolution-multi-large.png)

The coefficient panels compare the individual mass-spectral intensities.
They show L0glm and the alternative with the highest peak-level MCC.

![True versus estimated coefficients across all channels for L0glm and relaxed group LASSO.](deconvolution-multi-home-coefficients.png)

L0glm fits the Poisson model directly. The group-LASSO methods use a
weighted-Gaussian approximation with shared observation weights; CV uses four
parallel workers. [Explore the deconvolution examples and full
benchmark tables →](articles/deconvolution.html)

When peaks have different shapes, logconNMF can estimate a response dictionary
and then fit a log-concave profile for each component. GCMSprime handles
chromatogram files, quantification and spectral library search.
[logconNMF deconvolution](https://tomwenseleers.github.io/logconNMF/articles/log-concave-nmf.html) ·
[GCMSprime workflow](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html) ·
Related low-rank exponential-family packages: [autoGMF](https://tomwenseleers.github.io/autoGMF/) ·
[autoGTF](https://tomwenseleers.github.io/autoGTF/) ·
[autoGRRR](https://tomwenseleers.github.io/autoGRRR/)

## Choose a starting point

| I would like to… | Start here |
|---|---|
| Fit a model and make predictions | [Get started](articles/L0glm.html) |
| Choose a penalty by GIC or cross-validation | [Model selection](articles/selection.html) |
| Use weights, constraints or held-out early stopping | [Fitting controls](articles/controls.html) |
| Fit standard GLMs | [Regular GLM models](articles/regular-glm.html) |
| Fit counts, classes or survival outcomes | [Negative binomial](articles/negative-binomial.html) · [Multinomial](articles/multinomial.html) · [Cox](articles/cox.html) |
| Search a very large predictor set | [SIS / ISIS](articles/high-dimensional.html) |
| Screen and fit out-of-core designs or GWAS data | [File-backed data &amp; GWAS](articles/file-backed.html) |
| Select pairwise or three-way interactions | [Interaction effects](articles/interactions.html) |
| Compute post-selection standard errors &amp; posterior draws | [Coefficient inference](articles/inference.html) |
| Understand the mathematics | [Algorithm &amp; theory](articles/algorithm.html) |
| Compare speed and support recovery | [Benchmarks](articles/performance.html) |

## Foundations

The method builds on adaptive ridge and broken adaptive ridge, with an IRLS
implementation for generalized linear models. The [algorithm article](articles/algorithm.html)
develops the quadratic updates and their connection to sparse penalties, drawing
on [Frommlet & Nuel (2016)](https://doi.org/10.1371/journal.pone.0148620),
[Li et al. (2021)](https://doi.org/10.1016/j.jspi.2020.12.001) and
[Abergel, Bouaziz & Nuel (2024)](https://doi.org/10.1007/s11222-024-10440-6).
It also explains screening, grouped selection and likelihood-based scoring.
The adaptive updates also have a [hierarchical Bayesian and automatic relevance
determination (ARD) interpretation](articles/algorithm.html#a-hierarchical-bayesian-and-ard-view):
each ridge step estimates a Gaussian-prior MAP, then the prior scales adapt to
the fitted effects. Zero-centered skeptical priors tighten around small effects
and relax around strong ones.

## Citation

To cite **L0glm** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("L0glm")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/L0glm/authors.html#citation) page):

**Author(s):** Tom Wenseleers, Laura Lanzas, Christophe Vanderaa (KU Leuven)

**R package:**

> Wenseleers T, Lanzas L, Vanderaa C (2026). *L0glm: Scalable L₀ and Grouped L₀-Penalized Variable Selection for Generalized Linear Models*. R package version 0.2.0.9009, <https://tomwenseleers.github.io/L0glm/>.

```bibtex
@Manual{l0glm_pkg,
  title  = {L0glm: Scalable L₀ and Grouped L₀-Penalized Variable Selection for Generalized Linear Models},
  author = {Tom Wenseleers and Laura Lanzas and Christophe Vanderaa},
  year   = {2026},
  note   = {R package version 0.2.0.9009},
  url    = {https://tomwenseleers.github.io/L0glm/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T, Lanzas L, Vanderaa C (2026). *L0glm: Scalable L0- and Grouped L0-Penalized Generalized Linear Models in R*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/L0glm/blob/master/L0glm-paper/L0glm.pdf>.

```bibtex
@Misc{l0glm_paper,
  title        = {L0glm: Scalable L0- and Grouped L0-Penalized Generalized Linear Models in R},
  author       = {Tom Wenseleers and Laura Lanzas and Christophe Vanderaa},
  year         = {2026},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/L0glm/blob/master/L0glm-paper/L0glm.pdf}
}
```

## Acknowledgements

OpenAI Codex, using GPT-6 Astra and GPT-6.1 Sol, was used to optimize and
refactor code and help draft the documentation. The key ideas and methodological
decisions are the authors' own, and the authors take full responsibility for the
work presented here.