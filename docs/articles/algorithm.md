# GC/MS deconvolution: mathematical basis

Let Y=(y\_{ij})\in\mathbb R\_+^{n\times m} contain the observed ion
intensities, with scans i=1,\ldots,n in rows and mass channels
j=1,\ldots,m in columns. Deconvolution estimates the contributions of
individual compounds to the mean signal M=(\mu\_{ij}), together with a
smooth background. GCMSprime estimates the chromatographic point spread
function (PSF) and fits a common mass spectrum for each compound. Its
peak shape, retention time and abundance can vary between injections.

Write the weighted observation log likelihood as

\ell\_\nu(M;Y)=\sum\_{i=1}^n\sum\_{j=1}^m
w\_{ij}\ell\_\nu(y\_{ij};\mu\_{ij}),

where w\_{ij}\geq0 are supplied observation weights and \nu contains the
noise parameters. For quasipoisson data, the corresponding
quasi-likelihood has the Poisson mean-dependent part divided by the
estimated dispersion \phi. The same notation below covers likelihood and
quasi-likelihood; Section 5 specifies the noise models. The
[identification
article](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.md)
covers retention indices and spectral library search.

## Sparse spectra and log-concave profiles for count data

For a count matrix with time in rows and ions in columns, write the
expected signal in sample s as \mu\_{sij} = \epsilon + (B_s A_s)\_{ij} +
\sum\_{k=1}^K h\_{sik}p\_{kj}, \qquad p\_{kj}\ge0,\quad \sum_j p\_{kj}=1
. An absent compound has h\_{s\cdot k}=0. Otherwise its positive support
is a contiguous interval. For successive positive observations the
slopes (\log h\_{s,i+1,k}-\log h\_{sik})/(t\_{s,i+1}-t\_{si}) are
nonincreasing. This permits asymmetric peaks, including an abrupt change
of slope at the apex. Each h\_{sik} is the compound’s expected total ion
count in that scan. Two samples can have different peak shapes, widths,
areas and acquisition times.

With \operatorname{Var}(Y\_{sij})=\phi_s\mu\_{sij}, the conditional
updates minimize J =
2\sum\_{sij}\frac{y\_{sij}\log(y\_{sij}/\mu\_{sij})-y\_{sij}+\mu\_{sij}}{\phi_s} +
\lambda\_{\rm eff} \left\[\sum\_{k=1}^{K}(\lVert
p_k\rVert_0-1)+\sum\_{sk}d(h\_{s\cdot k})\right\]. Use 0\log 0=0. A
spectrum with u positive ions contributes u-1 free proportions. A
positive log profile on two or more scans contributes two endpoint
ordinates plus one dimension per interior strict decrease in log slope.
A single-scan support contributes one dimension and an absent profile
contributes zero. This is the dimension of the fitted face of the
log-concavity cone, conditional on support and knots. Searching over
their locations adds selection uncertainty. The working GIC uses
\lambda\_{\rm eff}=\kappa\log(p)\log\log(n). For a joint fit use
p=n=\sum_s n_s. The temporal information factor \kappa equals one for
independent residuals. Backgrounds are estimated on a fixed basis and
remain unpenalized. The fitted noise parameters add a constant charge to
the reported information criterion for that dataset.

The initial fit combines ion traces into at most 32 groups by default.
All subsequent rank decisions compare models on the original ions.

1.  **Find peaks in up to three injections at a time.** Calibrate the
    time-varying PSF to estimate the local peak width and choose a
    smooth background. With comparable scan grids, fit a [simultaneous
    log-concave
    NMF](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#grouped-selection-of-initial-peaks)
    to consecutive triplets in overlapping windows. Two injections form
    a single doublet. Each component shares one spectrum but can shift,
    broaden or disappear between injections. A final short group borrows
    context from the preceding samples. Incompatible grids use separate
    grouped PSF regressions. A single CDF uses a banded adaptive-ridge
    start.
2.  **Align and group spectra.** Reciprocal matches provide anchors for
    monotone alignment. Refit spectra on the original ions. Start with
    background-adjusted spectra near each apex. With two samples both
    apices may be mixed, so also try the spectra fitted over whole
    peaks. Visit candidates in decreasing order of spectral purity. A
    nonnegative mixture of up to eight similar spectra in overlapping
    aligned intervals can explain a mixed peak. When it cannot, retain a
    new spectral direction. With one sample, the time map is the
    identity.
3.  **Alternate two conditional updates.** Visit components in
    decreasing total abundance. To update one profile, put all other
    components and background in the offset. Compute per-scan
    conditional count estimates, project their logarithms onto the
    concavity cone with information weights, optimize the amplitude, and
    compare with keeping or removing the old profile using original-ion
    J. A curve reaching a window boundary can expand. For fixed
    profiles, refit a common spectrum from all occurrences. Compare each
    ion with zero using the same penalty and transfer the spectrum’s
    normalization into the profiles. Update the background.
4.  **Check ambiguous overlaps.** Test proposed local support exchanges
    and joint refits against the same original-channel objective. The
    default allows 12 initial sweeps and up to two exchange rounds, with
    at most ten refit sweeps after an accepted exchange. Relative
    objective improvement below 10^{-3} ends a round. Even with the true
    profiles as starting values, the fitted model can change because the
    data contain noise and the criterion penalises model complexity.

### Local rank search

Both full-chromatogram benchmarks use the local search included by
default for doublets and triplets. Set
`batch = list(coupling = list(penalty_search = FALSE))` to skip it, or
`penalty_search = TRUE` to include it with other count starts. In
particular, the search checks whether a spectrum detected in just one
injection can be explained by one or two spectra seen in other
injections. It uses aligned retention times to find candidates and
includes the full tails of recurring neighbours already active in that
injection. It holds the shared spectra fixed for this comparison and
refits the local log-concave profiles.

Write \Delta D for the change in dispersion-scaled deviance and \Delta
d_H for the change in total profile dimension, including removal of the
old profile. If the single-occurrence spectrum had u nonzero ions, the
change in the objective is

\Delta J=\Delta D+\lambda\_{\rm eff}\\\Delta d_H-(u-1)\\.

Removing its last occurrence saves u-1 spectral parameters. The
replacement must reduce J. A distinctive compound can therefore remain
in the fit even when it occurs only once. The [100-sample
simulation](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability)
includes 5,000 compounds, each present in ten samples.

The search can also adjust the limits of a profile, merge compatible
aligned peaks and transfer signal between overlapping profiles. A trial
with a stronger penalty may propose a sparser model. After refitting,
the original penalty determines acceptance. To explore a second blind
PSF and allow longer refinement, supply `alternative_X = TRUE`,
`penalty_search = TRUE` and `refinement_sweeps = 100L` in
`batch$coupling`. The two benchmark fits used the calibrated PSF alone.

With the spectra fixed, profiles in different samples have separate
likelihood contributions. With profiles fixed, the spectral likelihood
and ion inclusion penalty separate by ion. Workers therefore update
different samples or ion columns while preserving the component order
within each. The spectral sweep transfers the unit-sum normalization
into each profile after all ions have finished. Accepting a merge
changes the offsets of its neighbours, so merge decisions remain
sequential.

For simulated data a truth-based comparison has a precise
interpretation. Write \mu^\star=E(Y) and fix dispersion and weights. The
expected difference in Poisson deviances between any fixed \mu and
\mu^\star is 2\sum\[\mu^\star\log(\mu^\star/\mu)+\mu-\mu^\star\]/\phi,
which is nonnegative. On a single noisy dataset this inequality need not
hold. Adding a dimension penalty can also favor a simpler approximation
in expectation. A true-profile initialization consequently provides a
reference value for this dataset. In a grouped Poisson regression,
starting the fitted mean at HS+BA gives the correct first Fisher
weights. The support penalty and the sample score can still move the
coefficients away from their generating values.

Use `objective.trace=TRUE` to record original-channel deviance, the two
dimension counts, rank, occurrences and J after each block. The values
in `conditional_objective` use the saturated model as the deviance
reference. The
[`GIC()`](https://tomwenseleers.github.io/logconNMF/reference/model_criteria.html)
extractor includes the data-dependent likelihood constant and estimated
noise dimensions. Comparisons on the same observations and noise
specification give the same objective differences.

For simulated data, pass `truth.profiles` to
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
to compare the standard fit with the same solver initialized from known,
matched elution profiles. Both fits estimate spectra and abundances from
the measured counts. The signed empirical GIC gap compares the endpoints
of the two fits at the same penalty. The attainable reference depends on
the data and starting values. The full-chromatogram benchmark times the
blind fit and checks its estimated rank against the generating
compounds. [Simulation, measured rank and
timing](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html#local-rank-search).

Solver selection is automatic. Sections 3 and 4 give the component-count
penalty used for other noise families and for disk-backed joint
refinement.

## 1. Deconvolution based on a known peak shape

Suppose the response to a narrow input is a known **point spread
function (PSF)**, or peak shape function, g. Shifted copies form the
columns of X(g)\in\mathbb R\_+^{n\times p}, where p is the number of
candidate peak positions. The mean model is

M=X(g)C+BA+O,\qquad C\geq0,\quad A\geq0.

Here C\in\mathbb R\_+^{p\times m} contains the ion amplitudes,
B\in\mathbb R\_+^{n\times q} is a low-dimensional background basis, A
contains its coefficients, and O is optional known additive signal. A
nonzero row of C calls a peak using evidence from all mass channels.
Define its row-support size by

s(C)=\\C\\\_{2,0} =\sum\_{r=1}^{p}\mathbf 1\\\\C\_{r\cdot}\\\_2\>0\\.

The **grouped L_0 selection target** is

\mathcal G(C,A;g) =-2\ell\_\nu\\X(g)C+BA+O;Y\\+\lambda_g s(C).

The row charge \lambda_g applies once to all coefficients at one
candidate position. The background columns are compulsory and
unpenalised. This is a best subset of groups selection problem.

For incompatible scan grids or with
`batch = list(coupling = list(triplets = FALSE))`,
[logconNMF](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#individual-grouped-psf-starts)
uses
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
for individual grouped count regressions. If the regression uses r\>1
ion groups and the sample’s base penalty is \lambda_s, the row charge is
\lambda_g=(\sqrt{r/2}+\sqrt{\lambda_s})^2. For a single channel,
\lambda_g=\lambda_s.

A wide peak or a slowly varying baseline can give rise to a series of
narrow candidates. To check for an underestimated background, fit the
background basis to the total ion counts and iteratively set aside
positive excesses with dispersion-scaled Poisson deviance above \log n.
For the remaining scans, compare the counts with the background from the
grouped regression. If their median one-sided deviance exceeds \log n,
repeat selection with a provisional background fitted to those scans for
each ion group. Refit all retained coefficients jointly. The [two beer
samples](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html#calibrated-beer-example)
illustrate this route. Doublets and triplets use the quiet scans to
initialise their own backgrounds.

For a single CDF or a general likelihood fit, the banded working
regression uses adaptive ridge weights. Its [quarter-factor
calibration](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#single-matrices-and-general-likelihoods)
applies only to this initial fit. The joint rank search charges the full
penalty per fitted dimension.

For the GIC preset we use

\lambda\_{\rm IC}=\log p\\\log\log n,

with natural logarithms, following [Fan & Tang
(2013)](https://doi.org/10.1111/rssb.12001). Two other settings change
the selection penalty. Use `ic = "prediction"` for prediction or
`ic = "support"` for support recovery. The latter uses `alpha` as the
nominal family-wise error level (default 0.05). For simultaneous count
fitting, the original-ion criterion above charges separately for the
free ion proportions and the profile shapes. Section 3 describes the
compound-count convention for the general solver.

The sparse pulse-train formulation was inspired by [de Rooi & Eilers
(2011)](https://doi.org/10.1016/j.aca.2011.05.030). Our extensions add
an efficient information-criterion regularization preset, grouped
selection approximating BSGS, and likelihood-based treatment of Poisson
or overdispersed Poisson ion-intensity noise. In the overdispersed case,
the selection target is the corresponding **quasi-GIC**, with the
estimated variance scale retained in the quasi-likelihood. This is
especially useful for electron-multiplier measurements, whose variation
exceeds that of ideal ion counts.

## 2. Estimate an unknown or time-varying PSF

When g is unknown, the convolution model is bilinear in g and C. For a
fixed channel spike train c_j=C\_{\cdot j},

X(g)c_j=T(c_j)g,

where T(c_j) contains shifted copies of c_j.
[`logconNMF::blindDeco()`](https://tomwenseleers.github.io/logconNMF/reference/blindDeco.html)
alternates two updates.

1.  With g fixed, estimate the nonnegative spike trains C and the
    background coefficients A by grouped sparse regression on
    \[X(g),B\].
2.  With the spike trains fixed, regress each informative ion trace on
    T(c_j), keeping the background and known signal in the offset. A
    small quadratic penalty towards the current kernel stabilises
    estimates in the tails. Its weights stay fixed within each
    regression. By default the algorithm smooths the kernels under
    log-concavity, aligns them, normalises their areas and averages the
    informative channels.

The joint selection criterion is

\mathcal G(C,A,g) =-2\ell\_\nu\\X(g)C+BA+O;Y\\+\lambda_g s(C).

The solver refits the spike trains and backgrounds for each proposed
kernel and retains the fit with the lowest information criterion. The
quadratic penalty helps estimate the kernel. It does not enter the score
used to compare completed fits.

The same observation model is carried through both fits. With the
default quasipoisson model, the pooled dispersion is estimated first and
reused as a fixed inverse-variance scale. Poisson sets \phi=1; the other
supported noise families use their corresponding likelihoods. An alkane
standard with isolated peaks can provide the initial kernel, followed by
blind refinement on the sample.

For a time-varying PSF, repeat the local estimation in overlapping
windows centered at \tau_1\<\cdots\<\tau_R. Between adjacent anchors,
interpolate the log kernels and renormalize:

g_t=\frac{\exp\\(1-a)\log g_r+a\log g\_{r+1}\\}
{\sum\_\ell\exp\\(1-a)\log g\_{r\ell}+a\log g\_{r+1,\ell}\\}, \qquad
0\leq a\leq1.

Convex combinations of concave log profiles preserve log-concavity. Each
candidate peak receives the interpolated shape for its retention region,
giving a sparse, time-varying convolution design. The full-chromatogram
default uses ten PSF anchors. See [PSF estimation in
logconNMF](https://tomwenseleers.github.io/logconNMF/articles/estimate-psf.html)
for the calibration and windowed-estimation algorithms.

## 3. Compound- and concentration-dependent PSFs

A time-varying common PSF captures instrumental drift, while compound
chemistry and concentration can produce additional broadening, tailing
or overload. To accommodate these effects, each compound receives its
own profile in the factorization

\mu\_{ij}=\sum\_{r=1}^{K}H\_{ir}S\_{rj}+(BA)\_{ij}+O\_{ij}, \qquad
H,S,A\geq0.

The columns of H are elution profiles and the rows of S are mass
spectra. Each profile has unit sum and a contiguous positive support,
with

\Delta^2\log H\_{\cdot r}\leq0.

On an equally spaced scan grid this is equivalent, at interior positive
ordinates, to H\_{ir}^2\geq H\_{i-1,r}H\_{i+1,r}. For an irregular time
grid, the successive slopes of the log profile must be nonincreasing.

Log-concavity accommodates a broad range of chromatographic shapes:
Gaussian peaks, exponentially modified Gaussian peaks, and asymmetric
triangular or shark-fin-shaped acid peaks. Gaussian and exponential
profiles are log-concave, and their convolution remains log-concave;
this gives the exponentially modified Gaussian case. See [Saumard &
Wellner (2014)](https://doi.org/10.1214/14-SS107) for the closure
properties. Log-concavity implies unimodality and additionally
constrains the evolution of the rising and falling slopes. It therefore
provides stronger shape information than the unimodality constraint
commonly used in MCR-ALS, helping prevent shoulders and fragments from
being assigned to a single incoherent component. The MCR-ALS framework
and its constraints are reviewed by [de Juan, Jaumot & Tauler
(2014)](https://doi.org/10.1039/C4AY00571F).

For the general identity-link solver, the **compound-count objective**
is

J(H,S,A,K) =-2\ell\_\nu(HS+BA+O;Y)+\lambda_RK, \qquad
\lambda_R=m\kappa\lambda\_{\rm IC}.

Here m is the original number of mass channels and \kappa=1 for
independent observations; an optional temporal-correlation adjustment is
described in Section 5. Equivalently, dividing by m gives
-2\ell\_\nu/m+\kappa\lambda\_{\rm IC}K, with one rank-selection charge
per compound. Smooth background coefficients and profile complexity
receive no additional penalty under this compound-count convention.
Reported IC values use mK plus the number of estimated shared noise
parameters as their complexity count.

For fixed K, local conditional likelihood fits refine the spectra,
profiles and background. For example, updating compound r uses

\mu\_{ij}=R^{(-r)}\_{ij}+H\_{ir}S\_{rj}, \qquad
R^{(-r)}=BA+O+\sum\_{s\ne r}H\_{\cdot s}S\_{s\cdot},

so the remaining fitted signal is an offset. Only the affected scan
window needs updating. A constrained quadratic step in \log H\_{\cdot r}
uses the original intensity likelihood and is checked by backtracking.
This preserves the chosen noise model while imposing a hard shape
constraint. The spectra serve as covariates for the time profiles, with
current profiles and spectra supplying the starting values. The native
solver refines one log profile at a time and jointly refits the
overlapping spectra. Fine refinement has no additional shrinkage toward
zero or toward the starting peak shape. It normalizes each updated
profile and transfers its scale to the spectrum, preserving the fitted
contribution.

Final refinement also checks broader starting profiles when component
modes nearly coincide. Left, right and two-sided width expansions
preserve log concavity and are followed by local profile/spectrum
updates. With channel aggregation enabled, compatible
Poisson/quasi-Poisson fits screen these proposals in the existing ion
groups. Promising spectra are expanded using their current within-group
ion proportions. Both the candidate and a matched control are then
refined on **every original mass channel**. A restart is accepted only
when its complete original-data criterion improves relative to both the
current fit and the separately refined control, with background, noise
settings and compound count fixed. Cached control scores are discarded
after any accepted move. Other families, channel-specific scales,
nonscalar weights or nonzero offsets retain the original-channel
proposal screen. The [logconNMF
algorithm](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html)
gives the construction and mathematical pseudocode.

The model belongs to the broader class of [deviance matrix
factorization](https://doi.org/10.1214/23-EJS2174) and [generalized
matrix factorization](https://www.jmlr.org/papers/v23/20-1104.html)
models, with additional nonnegativity, log-concavity and rank selection.

## 4. Automatically estimate the true number of compounds present

The number of compounds is estimated together with their profiles and
spectra. Grouped deconvolution with the estimated time-varying PSF first
supplies a statistically grounded set of candidate components. An
unusually broad or tailed compound can initially produce several nearby
components; spectral similarity identifies plausible fragments of the
same compound.

In the general solver, the starting search uses an unadjusted IC preset
to retain a useful pool of candidate components while their shapes are
being refined. Final rank selection then applies the requested
working-correlation multiplier \kappa. The initialization and final
criterion have separate ledgers when their penalties differ.

The algorithm then proposes fusions of correlated spectra whose profiles
overlap and whose combined elution profile is compatible with
log-concavity. Local profile and spectral refinement assesses each
proposal under the rank-selection objective. Unsupported components can
be deleted, and residual-supported components can be added. For a move
from K to K', acceptance is based on

\Delta J=-2\\\ell\_\nu(M';Y)-\ell\_\nu(M;Y)\\ +\lambda_R(K'-K)\leq0,

up to numerical tolerance. The noise parameters and numerical rank
penalty are held fixed during these comparisons. This balances
explanatory power against the number of compounds, yielding an
automatically selected factorization rank and a data-driven estimate of
the underlying compound count.

For a small fragment contained within a broad peak, spectral similarity
can be informative even when the two profile shapes differ
substantially. The final pass considers fragments with spectral cosine
at least 0.97, at least 99% of their profile mass inside the broad
parent’s 1%-height interval, and at most 15% of its area. The parent’s
FWHM must exceed four times the calibrated narrow-peak FWHM. A proposed
merge and an unmerged control receive the same local joint-refinement
budget. All original ion channels enter the decision. The other fitted
components and background remain in an offset, and local windows include
the entire support of each component whose spectrum changes.

The combination of grouped sparse PSF-based initialization, noise-aware
log-concave refinement and explicit compound-count selection extends
conventional fixed-rank MCR-ALS formulations by selecting the rank
during refinement. Automatic component determination also appears in
other GC/MS approaches, including [ADAP-GC
4.0](https://doi.org/10.1021/acs.analchem.9b01424); here it is
integrated with the rank-penalized, shape-constrained likelihood.

For speed, initialization and fusion can aggregate ion traces into at
most 32 size-adjusted groups. In the general solver the compound charge
retains the original m, and final refinement and acceptance checks use
every original channel. Thus the fitted spectra retain low-abundance
diagnostic ions. The [logconNMF mathematical
article](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html)
gives the precise initialization, constrained solvers and pseudocode.

## 5. Modelled smooth background and flexible noise models

A low-dimensional nonnegative B-spline basis represents the smooth
background BA. Its coefficients are compulsory, unpenalized terms and
are fitted conditionally on the compound signal. The basis is
deliberately much smoother than an individual peak: full chromatograms
can follow slow baseline drift, while short windows can use a constant
background. A lower-quantile background estimate initializes calibration
peak detection.

For automatic background construction, let w denote the median PSF full
width at half maximum in scans. The cubic basis dimension is
q=\max\\4,\min(40,3+\lceil n/(50w)\rceil)\\, placing knots approximately
50 narrow-peak FWHMs apart. Each basis coefficient has its own
nonnegative mass spectrum, so background composition can change
gradually with time. Rank selection is conditional on this chosen
background basis; background flexibility is not itself charged by the
compound-rank penalty.

EI mass-spectrometric intensities commonly exhibit overdispersed
counting variation. Ion arrivals are approximately Poisson, while the
stochastic gain of the electron multiplier adds variation to the
recorded intensity. In a simple compound-Poisson representation,

Y=\sum\_{a=1}^{N}G_a,\quad N\sim\operatorname{Poisson}(\Lambda), \qquad
\operatorname{E}(Y)=\Lambda\operatorname{E}(G),\quad
\operatorname{Var}(Y)=\Lambda\operatorname{E}(G^2).

Consequently, variance is proportional to the mean, with a scale
determined by detector gain and the intensity units. This motivates an
overdispersed Poisson working model for GC/MS electron-multiplier
signals; additional electronics and digitization can also contribute
noise. See [Ipsen (2015)](https://doi.org/10.1021/ac503554u) for a
physical derivation of mass-spectral intensity variation.

The default is therefore **quasipoisson with estimated dispersion**:
\operatorname{Var}(Y\_{ij})=\phi\mu\_{ij}, implemented as
`family=quasipoisson("identity")`. With \widehat\phi fixed, the
mean-dependent quasi-likelihood is

Q(M;Y)=\frac{1}{\widehat\phi}
\sum\_{ij}w\_{ij}\\y\_{ij}\log\mu\_{ij}-\mu\_{ij}\\.

Thus quasi-GIC comparisons use Poisson deviance divided by \widehat\phi,
together with the same compound-count penalty. The package reports these
quasi-criteria through its regular IC methods.

Eight identity-link signal models are available:

| Model | Conditional variance or observation convention |
|:---|:---|
| Gaussian | \sigma^2 |
| Poisson | \mu |
| Quasipoisson | \phi\mu |
| Negative binomial, NB2 | \mu+\mu^2/\theta |
| Negative binomial, NB1 | \phi\mu, with \phi\geq1 |
| Gamma | \phi\mu^2; zeros are left-censored below the specified detection limit |
| Common-scale Gamma | b_0\mu for the latent signal, with the same censoring convention |
| Inverse Gaussian | \phi\mu^3 (positive intensities) |

Noise parameters are pooled across channels. Fourth- and eighth-order
temporal differences suppress the smooth signal and estimate marginal
variation; their relationship also supports a lag-one covariance
estimate. GCMSprime reuses the calibrated noise specification for PSF
estimation and factorization. This keeps candidate-rank comparisons on a
common noise scale. An optional negative NB2 `theta` start permits
subsequent likelihood-based updates as documented in logconNMF.

For temporally correlated scan noise, the working information adjustment
\kappa=1+2\widehat\rho_1 increases the rank charge. The marginal
variance remains in the observation model. Pearson residuals use that
marginal mean-variance relationship, allowing residual heatmaps to
compare strong and weak ion channels on a common scale.

## 6. Integrate and inspect each sample

With \sum_iH\_{ir}=1, S\_{rj} is the discrete integrated intensity of
ion j in compound r. The total-intensity profile is
P\_{ir}=H\_{ir}\sum_jS\_{rj}, and the normalized spectrum is
T\_{rj}=S\_{rj}/\sum_jS\_{rj}, preserving HS=PT. GCMSprime reports both
discrete totals and time-weighted integrated areas, alongside sample
names, retention times, widths and compound IDs. Profiles and spectra
are ordered by apex retention time by default.

Trace plots overlay fitted compounds on background-corrected observed
ion traces. Heatmaps show observations, corrected observations, fitted
signal and Pearson residuals. Profile/spectrum panels show the recovered
shapes and ion patterns. The [single-sample
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.md)
demonstrates the CDF workflow and MSP, Excel and PDF outputs.

## 7. Analyze samples together

One compound can elute earlier in one injection, tail in a second and be
absent from a third. The triplet fits allow all three possibilities
while sharing a spectrum. After matching peaks across triplets, we
refine the profiles, spectra and backgrounds jointly over the full
batch.

High-confidence spectral matches supply alignment anchors. Each anchor
is the leading 1%-height crossing plus half the width of a small peak in
that region, reducing tail-related timing shifts. A robust, smooth
monotone map captures retention-time drift, with concentration-related
anchor motion accounted for separately.

A candidate aligned to a neighbouring peak can contain more than one
compound. Let u be its unit-length spectrum and A the matrix of nearby
candidate spectra. If the squared nonnegative least-squares residual
\min\_{w\ge0}\\u-Aw\\\_2^2 is below 1-0.98^2, the current dictionary
explains the candidate. Otherwise it contributes a new direction. The
count criterion charges once for each shared spectrum and separately for
the fitted log-heights of every occurrence, including its amplitude.

The default conditional count fit uses the [sparse spectrum and profile
criterion](#conditional-count-objective). For G shared spectra and L
detected sample–compound occurrences over m original mass channels, the
general identity-link solver uses the compound-count criterion

J=-2\sum_s\ell\_{\nu_s}(M_s;Y_s) +\kappa\lambda\_{\rm
IC}\\(m-1)G+L+d\_\nu\\.

The m-1 coordinates of each unit-sum spectrum and one amplitude per
occurrence give the selection count. The term d\_\nu counts estimated
noise parameters. For one sample, G=L=K gives the same mK compound count
as in Section 3. The GIC preset for both joint fits uses the total scan
count for both of its dimension inputs.

The count fit constrains the profile on the original scan times. The
reported aligned profile is divided by the bin-width ratio \Delta
u/\Delta t so its integral equals the native area after scaling by the
occurrence amplitude. The general likelihood solver constrains the
aligned profile directly. Both use the measured scans. Known exposure
can be supplied for integrated counts.

GCMSprime stores the original observations by sample and releases the
import copies once the joint store is ready. The conditional solver
estimates the space required for the observations, fitted means and
background. If that exceeds 60% of available memory it reconstructs
predictions from the factors in blocks. Otherwise it caches them in two
scratch files. The criterion and the data used to score a rank change
are the same in both modes. On 64-bit Windows the solver maps the files
where possible. [Storage
options](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#working-storage)
allow a smaller budget or explicit block I/O. Time-interval searches
avoid an all-pairs distance matrix. Missing occurrences have `NA` areas.

See [multiple-sample
deconvolution](https://tomwenseleers.github.io/GCMSprime/articles/multisample.md)
for the directory workflow and [logconNMF’s simultaneous
model](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#simultaneous-model)
for its objective and mathematical specification.

## 8. Identify the recovered compounds

GCMSprime imports open and commercial spectral libraries. Alkane-derived
retention indices first restrict candidate identities to compounds
compatible with the selected stationary phase and RI tolerance. Spectral
similarity then ranks those candidates. Consensus IDs connect repeated
occurrences to a unique-compound summary across the experiment.

[Retention indices and spectral
identification](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.md)
describes diagnostic-ion alkane assignments, calibration, column
classes, spectral distances and ion weighting. The [library-search
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/library-search.md)
gives executable calls and annotated exports.

## Parallel processing and sample-specific peak shapes

`ncores` sets the total thread budget for a batch. File import and noise
estimation run independently by sample. For count data, GCMSprime then
refines the common point spread function (PSF) in independent
retention-time windows. Use `psf_control = list(workers = 1L)` to
process the windows one at a time, or set `workers` up to the number of
windows and available threads. The order of the fitted windows is fixed
before interpolation.

Independent blocks or individual fits run in parallel within the core
and memory budgets. `batch$workers` limits concurrency. Each injection
retains its measured scan times and noise calibration. During joint
refinement, profile updates run across samples and spectral updates
across mass channels. A merger is retained if it reduces the
original-ion GIC for the batch.

### Disk-backed refinement in the general identity-link solver

A shared aggregation is learned from summed chromatograms in common time
bins. Matching and Poisson/quasipoisson profile proposals use these ion
groups; proposal acceptance and spectral estimation use the original
mass channels. The common grid is used only to learn the groups. Each
worker loads its sample into RAM for the independent fit. During
simultaneous refinement, the fit reads bounded blocks of original
observations from disk to evaluate the likelihood and update spectra and
backgrounds. With preclustering, aggregate matrices are cached in RAM by
default. Count-family workers can also retain one original matrix up to
64 MiB and its equally sized likelihood-normalizer cache; larger samples
keep streaming blocks. Buffers belong to the active fit and are released
on return or error. `batch=list(cache=FALSE)` disables persistent input
caches. Profile updates that work directly on the original channels and
enabled noise updates can load a full assigned sample into RAM.

Likelihood values already obtained during spectral scoring are reused
rather than recomputed. Data-only likelihood constants remain in
absolute GIC scores; they cancel algebraically in local acceptance
checks. Background fits that already satisfy the existing convergence
criterion need no additional solve. These changes preserve the noise
model, iteration budgets, grouping rules and original-channel checks.

With shared spectra fixed, profiles and backgrounds can be updated
independently across samples. Spectral contributions are then pooled in
acquisition order. The spectral fusion queue retains unaffected
candidates and refreshes only edges incident to a merged compound,
preserving the greedy selection rule. These execution details and the
complete objective are given in the [logconNMF
algorithm](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#parallel-samples-and-bounded-memory-updates).
