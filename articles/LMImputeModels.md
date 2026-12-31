# lm_impute: the models for missing values

## Purpose

`lm_impute` fits one linear model per protein. Its parameter
`lod_weight` sets which proteins get missing values entered into that
model, with which weight and at which value. This vignette states the
models. The simulation that compares them is in the prolfquabenchmark
article [Simulated
missingness](https://prolfqua.github.io/prolfquabenchmark/vignettes/Missingness_simulation.html).

Fitted to its observed values alone, as `lm` fits it, a protein loses
its missing values. A group without observations has no mean, so its
contrasts cannot be estimated. Values go missing mostly at low
intensity, so the observed mean of a partly observed group is too high.
The modes enter missing values into the model in different ways:

- `"rescue"`, the default: refits only the proteins whose observed-data
  fit fails, each missing value at the LOD
- `"rescue_empty"`: as `"rescue"`, but enters only the missing values of
  groups without observations
- `"detection"` and `"detection_p0_sample"`: refit every protein with
  missing values, each missing value weighted by a detection curve
- `"tobit"`: enters the mean of the response below a per-sample
  threshold
- `"posterior"`: enters the posterior mean of the missing response

The section [Where the modes differ](#where-the-modes-differ) at the end
compares them step by step.

The mode is set in the method list:

``` r
build_contrast_analysis(lfqdata, "~ group_", contrasts, method = list(name = "lm_impute", lod_weight = "tobit"))
```

The figures compute the formulas of this vignette on one simulated
dataset: 2000 proteins, two groups of four samples (Ctrl: S1-S4, Trt:
S5-S8), 20% of the proteins differ by a log2 fold change of 1. Every
sample censors values at low intensity, half of them at 20.5, and loses
5% of its values at random. S1 is censored deeper, half at 21.5; S5
loses 25% at random.

## Notation

A hat marks the observed-data fit, a tilde the refit. Symbols used in
one section only ($`\tilde\mu_{ig}`$, $`\alpha_{ij}`$, $`\eta_{ij}`$,
$`\lambda_{ij}`$, $`\kappa_i`$, $`\omega_{ij}`$, $`f_{ij}`$) are defined
there.

Data:

- $`i`$: protein; $`j`$: sample; $`g`$: group, one combination of factor
  levels (in `~ group_`, a level of `group_`)
- $`y_{ij}`$: response (log2 intensity); $`m_{ij}`$: 1 if the value is
  missing, 0 if observed
- $`O_i`$, $`M_i`$: samples in which protein $`i`$ is observed or
  missing; $`n_i = |O_i|`$
- $`O_{ig}`$, $`M_{ig}`$: the same within group $`g`$;
  $`n_{ig} = |O_{ig}|`$ observed, $`k_{ig} = |M_{ig}|`$ missing,
  $`n_g = n_{ig} + k_{ig}`$ samples; $`\bar y_{ig}`$: mean of the
  observed values
- $`w_{ij}`$: observation weight, by default the number of peptides
  (`nr_children`); an observation of weight $`w_{ij}`$ has variance
  $`\sigma_i^2 / w_{ij}`$
- $`\bar w_i = n_i / \sum_{j \in O_i} w_{ij}^{-1}`$: weight of a typical
  observation of protein $`i`$, the harmonic mean of its observed
  weights; $`\bar w_i = 1`$ without weights

Linear model:

- $`\mathbf d_j`$: row of sample $`j`$ in the design matrix of the model
  formula (e.g. `~ group_`); $`p`$: number of coefficients
- $`\mathbf D_i`$, $`\mathbf W_i`$: design matrix and diagonal weight
  matrix of the rows of a fit
- $`\boldsymbol\beta`$: coefficients; $`\hat{\boldsymbol\beta}_i`$,
  $`\hat\sigma_i`$: observed-data fit; $`\tilde{\boldsymbol\beta}_i`$,
  $`\tilde\sigma_i`$, $`\tilde r_{ij}`$: refit, its residual standard
  deviation and residuals
- $`\sigma_i`$: residual standard deviation of protein $`i`$ per unit
  weight; $`\hat\sigma_{ci} = \hat\sigma_i / \sqrt{\bar w_i}`$: that of
  a typical observation
- $`x_{ij} = \mathbf d_j^\top \hat{\boldsymbol\beta}_i`$: value of the
  observed-data fit at a cell; in `~ group_` the same for all cells of a
  group, $`x_{ig}`$, the observed mean
- $`\mathbf c`$: contrast; $`s_0^2`$, $`d_0`$: prior variance and
  degrees of freedom of limma’s moderation

Missing values:

- LOD, $`\tau`$: limit of detection and the uncertainty of the mean it
  stands in for; $`\tau_i`$, $`\hat\sigma^{O}_{ci}`$, $`\mathbf u_i`$:
  the LOD term of a protein (section [The refit](#the-refit))
- $`\pi_{ij} = \Pr(m_{ij} = 1)`$: probability that the value is missing,
  the detection curve; $`a`$, $`b`$: its intercept and slope; $`s_j`$:
  its sample term
- $`P_{ij}`$: weight of a missing cell in the refit, relative to a
  typical observation. In the curve modes it is the censoring
  probability, $`\pi_{ij}`$ with the random loss removed (section
  [Random loss](#random-loss)); in `"rescue"` it is 1. $`v_{ij}`$: value
  entered for the missing cell
- $`p_0`$, $`p_{0j}`$: rate of random loss, for all samples or per
  sample; $`t`$, $`t_j`$: threshold where the censoring probability is
  1/2
- $`\phi`$, $`\Phi`$: density and distribution function of the standard
  normal

## The observed-data fit

Every mode starts from the weighted least-squares fit to the observed
values:

``` math
\hat{\boldsymbol\beta}_i = \arg\min_{\boldsymbol\beta} \sum_{j \in O_i} w_{ij} \left(y_{ij} - \mathbf d_j^\top \boldsymbol\beta\right)^2,
\qquad
\hat\sigma_i^2 = \frac{1}{n_i - p} \sum_{j \in O_i} w_{ij} \left(y_{ij} - \mathbf d_j^\top \hat{\boldsymbol\beta}_i\right)^2 .
```

A typical observation has standard deviation
$`\hat\sigma_{ci} = \hat\sigma_i / \sqrt{\bar w_i}`$. Its value at a
cell is $`x_{ij} = \mathbf d_j^\top \hat{\boldsymbol\beta}_i`$; in
`~ group_` that is the observed mean of the cell’s group. A cell is
*predictable* when the fit has no NA coefficient and every factor level
of $`\mathbf d_j`$ is observed for protein $`i`$. A cell of a group
without observations is not.

The fit *fails* for a protein when it has no fit, is singular, or has
fewer coefficients than the other proteins, usually because a group has
no observations.

## The limit of detection (LOD)

One value for the whole dataset:

1.  A group is a protein in one combination of factor levels.
2.  Collect the observed values of the groups observed in at most half
    of their samples: groups seen once first, then twice, and so on,
    until there are at least 100 values.
3.  The LOD is the 10% quantile of these values.
4.  With fewer than 100 values, collect from all partly observed groups
    the same way and take the 5% quantile; with fewer still, the 1%
    quantile of all observed values.

The LOD stands in for the mean of a group the data never saw, and that
mean is unknown by about $`\tau`$, the root mean squared distance of the
collected values from the LOD. A LOD given with `lod =` gets its
$`\tau`$ from the same values.
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md) of
the analysis lists both under the `build_model` step.

## rescue

Only proteins whose observed-data fit fails are refitted. The refit adds
one row per missing cell, at the LOD, with the weight $`\bar w_i`$ of a
typical observation: in the notation of the next section,

``` math
P_{ij} = 1, \qquad v_{ij} = \text{LOD},
```

while observed values stay as they are, also below the LOD. The variance
is always borrowed: the median $`\hat\sigma`$ of the proteins with an
observed-data fit, or their element-wise median covariance matrix. The
rows at the LOD share one error, the distance of the unknown means from
the LOD, which adds the LOD term to the covariance (section [The
refit](#the-refit)). The refit serves only the contrasts that need it: a
contrast the protein’s observed-data fit estimates and tests,
e.g. between two observed groups with residual degrees of freedom, comes
from that fit, with $`\hat\sigma_i`$ and its degrees of freedom, as in
`lm`. All other proteins keep their observed-data fit, so their missing
values are left out.

## The refit

In general, a refitted protein gets one row per missing cell, with value
$`v_{ij}`$ and weight $`P_{ij} \bar w_i`$, $`P_{ij}`$ times the weight
of a typical observation:

``` math
\tilde{\boldsymbol\beta}_i = \arg\min_{\boldsymbol\beta} \left[ \sum_{j \in O_i} w_{ij} \left(y_{ij} - \mathbf d_j^\top \boldsymbol\beta\right)^2 + \sum_{j \in M_i} P_{ij} \bar w_i \left(v_{ij} - \mathbf d_j^\top \boldsymbol\beta\right)^2 \right].
```

Multiplying every weight $`w_{ij}`$ by a constant changes neither the
refit nor its tests. In `~ group_` with $`w_{ij} = 1`$, the mean of
group $`g`$ becomes

``` math
\tilde\mu_{ig} = \frac{\sum_{j \in O_{ig}} y_{ij} + \sum_{j \in M_{ig}} P_{ij}\, v_{ij}}{n_{ig} + \sum_{j \in M_{ig}} P_{ij}} ,
```

so $`P_{ij}`$ is how much a missing value counts relative to a typical
observation. With $`P_{ij} = 0`$ for all missing cells, the refit is the
observed-data fit.

The residual variance counts the entered rows with their weights, but
not in the degrees of freedom:

``` math
\tilde\sigma_i^2 = \frac{1}{n_i - p} \left[ \sum_{j \in O_i} w_{ij}\, \tilde r_{ij}^2 + \sum_{j \in M_i} P_{ij} \bar w_i\, \tilde r_{ij}^2 \right],
\qquad
\widehat{\operatorname{Var}}(\tilde{\boldsymbol\beta}_i) = \tilde\sigma_i^2 \left(\mathbf D_i^\top \mathbf W_i \mathbf D_i\right)^{-1},
```

with $`\tilde r_{ij}`$ the residuals of the refit, and $`\mathbf D_i`$,
$`\mathbf W_i`$ the design and weights of all its rows. With
$`n_i - p < 2`$, $`\tilde\sigma_i`$ is borrowed: the median
$`\hat\sigma`$ of the proteins with an observed-data fit
(`borrow_method = "sigma"`), or their element-wise median covariance
matrix (`"vcov"`). The degrees of freedom are then $`\max(n_i - p, 1)`$
(`df_method = "observed"`) or the median of those proteins
(`"borrowed"`).

The rows entered at the LOD share one error, the distance of the unknown
means from the LOD, with standard deviation
$`\tau_i = \sqrt{\tau\, \hat\sigma^{O}_{ci}}`$: the geometric mean of
the dataset’s $`\tau`$ and $`\hat\sigma^{O}_{ci}`$, the residual
standard deviation of a typical observation of the protein, from its
observed values regressed on the refit’s design. A protein whose
observations vary little gets a smaller $`\tau_i`$. Without residual
degrees of freedom among the observed values, $`\hat\sigma^{O}_{ci}`$ is
the standard deviation the refit’s variance uses,
$`\tilde\sigma_i / \sqrt{\bar w_i}`$. The coefficients move by
$`\mathbf u_i`$ per unit shift of the LOD, the weighted least-squares
fit of the refit’s design on the LOD’s share of each row’s value (1 at
the LOD, $`1 / (n_{ig} + 1)`$ for the detection value of section [The
detection value](#the-detection-value), 0 for observed rows), so their
covariance gains a term:

``` math
\widehat{\operatorname{Var}}(\tilde{\boldsymbol\beta}_i) = \tilde\sigma_i^2 \left(\mathbf D_i^\top \mathbf W_i \mathbf D_i\right)^{-1} + \tau_i^2\, \mathbf u_i \mathbf u_i^\top .
```

A contrast of an empty group against a complete one gains $`\tau_i^2`$;
a contrast of two groups without LOD rows gains nothing. A contrast that
no observed value enters,
$`\mathbf c^\top (\mathbf D_i^\top \mathbf W_i \mathbf D_i)^{-1} \mathbf D_{O_i}^\top \mathbf W_{O_i} = \mathbf 0`$
with $`\mathbf D_{O_i}`$ and $`\mathbf W_{O_i}`$ the rows of the
observed values, compares entered values only, e.g. two groups both
entirely at the LOD: it is not estimated, and `get_missing()` lists it.

Contrasts $`\mathbf c^\top \tilde{\boldsymbol\beta}_i`$ are tested as
for `lm`: limma’s empirical Bayes moderation squeezes the variances
$`\tilde\sigma_i^2`$ towards a common prior before the $`t`$-test. The
term $`\tau_i^2 (\mathbf c^\top \mathbf u_i)^2`$ is added after the
moderation, unchanged. A borrowed $`\tilde\sigma_i`$ has no degrees of
freedom of its own: its moderated variance is the prior, with the
prior’s degrees of freedom, and it does not enter the estimate of the
prior. `limma_impute` and `limma_voom_impute` do the same, with the
dataset’s $`\tau`$ in place of $`\tau_i`$.

## The detection curve

The modes `"detection"`, `"detection_p0_sample"` and `"tobit"` refit
every protein with missing values. The weight comes from a detection
curve: how the share of missing values in a group depends on the group’s
level. The level of a missing value is unknown, so the curve uses the
observed-data fit at its cell, $`x_{ij}`$. In `~ group_`, the model of
this section, that is $`x_{ig}`$, the mean of the observed values of
protein $`i`$ in group $`g`$, the same for every cell of the group,
missing or observed. Of the $`n_g`$ samples of the group, $`k_{ig}`$ are
missing. `"detection"` and `"detection_p0_sample"` fit

``` math
k_{ig} \sim \operatorname{Binomial}(n_g, \pi_{ig}), \qquad \operatorname{logit} \pi_{ig} = a + b\, x_{ig} ,
```

with $`\pi_{ig}`$ the probability that a value of the group is missing.
In R this is `glm(cbind(k, n - k) ~ x, family = binomial)`, or the same
fit on the cells, `missing ~ x`, each cell with the $`x_{ig}`$ of its
group.

The fit works on the cells. Every cell of a group gets the group’s
$`x_{ig}`$, observed or missing, and $`m_{ij} = 1`$ if it is missing, 0
if it is observed. For one protein, group Ctrl:

| sample | response $`y_{ij}`$ | $`m_{ij}`$ | $`x_{ig}`$, mean of the observed values |
|----|----|----|----|
| S1 | NA | 1 | 21.1 |
| S2 | 21.3 | 0 | 21.1 |
| S3 | 21.1 | 0 | 21.1 |
| S4 | 20.9 | 0 | 21.1 |

Each cell is a Bernoulli trial,

``` math
m_{ij} \sim \operatorname{Bernoulli}(\pi_{ij}), \qquad \operatorname{logit} \pi_{ij} = a + b\, x_{ig} ,
```

and [`glm()`](https://rdrr.io/r/stats/glm.html) chooses $`a`$ and $`b`$
to maximise the log-likelihood over all cells of all proteins and
groups,

``` math
\log L(a, b) = \sum_{i, j} \Big[ m_{ij} \log \pi_{ij} + (1 - m_{ij}) \log (1 - \pi_{ij}) \Big] .
```

A missing cell pulls the curve up at its $`x`$, an observed cell pulls
it down. The four cells above share
$`\pi = \operatorname{logit}^{-1}(a + b \cdot 21.1)`$ and add
$`1 \cdot \log \pi + 3 \cdot \log(1 - \pi)`$; alone they would put
$`\pi`$ at 1/4. Since all cells of a group share $`x_{ig}`$, their sum
is the binomial log-likelihood of $`k_{ig}`$ missing out of $`n_g`$, up
to a constant: the cell fit and the binomial fit are the same.

The figure below shows the data the curve is fitted to: one point per
protein and group of the simulated data, at its share missing
$`k_{ig} / n_g`$. Each group has 4 samples and at least one observation,
so the share is 0, 1/4, 2/4 or 3/4. The groups without observations,
with no $`x_{ig}`$, enter the curve at $`x = \text{LOD}`$ (section
[Cells without a prediction](#cells-without-a-prediction)).

![The data of the detection curve. Points: one per protein and group
with at least one observation, at its share of missing values k / n (n =
4), jittered vertically; x is the mean of its observed values. Line: the
fitted missing probability of \`"detection"\`, \`missing ~
x\`.](LMImputeModels_files/figure-html/group-curve-1.png)

The data of the detection curve. Points: one per protein and group with
at least one observation, at its share of missing values k / n (n = 4),
jittered vertically; x is the mean of its observed values. Line: the
fitted missing probability of `"detection"`, `missing ~ x`.

### Random loss

A value can be lost at random, with probability $`p_0`$ independent of
intensity, or censored because its intensity is low, with probability
$`\pi^c(x)`$. With the two independent, the missing rate is

``` math
\pi(x) = p_0 + (1 - p_0)\, \pi^c(x)
\quad \Longrightarrow \quad
\pi^c(x) = \frac{\pi(x) - p_0}{1 - p_0} .
```

At high intensity nothing is censored, so $`p_0`$ is estimated as the
observed missing rate of the predictable cells whose $`x_{ij}`$ lies in
the top quarter of all $`x`$. `"detection"` estimates one $`\hat p_0`$;
`"detection_p0_sample"` and `"tobit"` estimate $`\hat p_{0j}`$ per
sample, from the top quarter of that sample’s $`x`$. The weight is the
censoring probability:

``` math
P_{ij} = \max\left(0,\ \frac{\hat\pi_{ij} - \hat p_0}{1 - \hat p_0}\right).
```

With random loss only, $`\hat\pi \approx \hat p_0`$ and
$`P_{ij} \approx 0`$: the refit is the observed-data fit. With censoring
only, $`\hat p_0 \approx 0`$ and $`P_{ij} = \hat\pi_{ij}`$.

The figure below shows the curve of `"detection"` on the simulated data.
Above $`x \approx`$ 23.2, the top quarter, the missing rate is the
random loss $`\hat p_0 =`$ 0.08; the weight $`P`$ removes it and reaches
0 where the curve meets $`\hat p_0`$. The threshold $`t`$ is where $`P`$
reaches 1/2.

![The detection curve of \`"detection"\`, \`missing ~ x\`. Points:
missing rate of the predictable cells in bins of x (bins of at least 30
cells); a group with an observation loses at most 3 of its 4 values,
hence the ceiling at 0.75. The cells of groups without observations
enter the curve at x = LOD, all missing (cross); they lift the curve
above the points at low x. Black: the fitted missing rate; dashed: p0;
blue: the weight P; t: where P reaches
1/2.](LMImputeModels_files/figure-html/detection-curve-1.png)

The detection curve of `"detection"`, `missing ~ x`. Points: missing
rate of the predictable cells in bins of x (bins of at least 30 cells);
a group with an observation loses at most 3 of its 4 values, hence the
ceiling at 0.75. The cells of groups without observations enter the
curve at x = LOD, all missing (cross); they lift the curve above the
points at low x. Black: the fitted missing rate; dashed: p0; blue: the
weight P; t: where P reaches 1/2.

### The detection value

`"detection"` and `"detection_p0_sample"` enter a missing value with
weight $`P_{ij}`$ at

``` math
v_{ij} = \frac{\text{LOD} + n_{ig}\, \bar y_{ig}}{n_{ig} + 1} ,
```

with $`n_{ig}`$ and $`\bar y_{ig}`$ the number and mean of the observed
values of protein $`i`$ in the group $`g`$ of the missing cell, a
combination of factor levels as for the LOD. The LOD counts as one more
value of the cell’s group, so the value lies between the LOD and the
group’s observed mean, and at the LOD where the group has no
observations.

### Cells without a prediction

The curve, the weight $`P_{ij}`$ and the values above hold for
*predictable* cells, those of a protein whose observed-data fit
estimates every coefficient and of a group with observations. Every
other missing cell, in a group without observations or in a protein
whose fit fails, enters the curve at $`x_{ij} = \text{LOD}`$, and enters
the refit in all curve modes with weight 1 everywhere and with the LOD
term: at the LOD, or at the detection value in `"detection"` and
`"detection_p0_sample"` (the LOD when $`n_{ig} = 0`$). The LOD term,
with $`\tau_i = \sqrt{\tau\, \hat\sigma^{O}_{ci}}`$, is derived in the
section [The refit](#the-refit).

## Per-sample curves

`"detection_p0_sample"` keeps the curve of `"detection"` and estimates
the random loss per sample, $`\hat p_{0j}`$ from the top quarter of that
sample’s $`x`$ (section [Random loss](#random-loss)).

`"tobit"` fits the curve per sample. The cells of one group lie in
different samples, so it works on the cells: cell $`j`$ of group $`g`$
is missing ($`m_{ij} = 1`$) or observed ($`m_{ij} = 0`$), at the
$`x_{ig}`$ of its group,

``` math
\Pr(m_{ij} = 1) = \pi_{ij}, \qquad \operatorname{logit} \pi_{ij} = a + b\, x_{ig} + s_j ,
```

in R `missing ~ x + sample`. The log-likelihood is the sum above with
this $`\pi_{ij}`$. The four cells of the table no longer share one
probability: S1 has
$`\operatorname{logit} \pi = a + s_1 + b \cdot 21.1`$, S2
$`a + s_2 + b \cdot 21.1`$, and so on.

The simulated data have 8 samples, S1-S4 in group Ctrl and S5-S8 in
group Trt, and 2000 proteins: 16000 cells. `"tobit"` fits one logistic
regression to all of them. Each cell enters once, with its 0 or 1 and
the $`x`$ of its group; the cells of groups without observations enter
at $`x = \text{LOD}`$. The fit estimates one slope $`b`$, shared by all
samples, and one intercept $`a + s_j`$ per sample. A sample’s curve is
this one fit evaluated with that sample’s intercept: all curves have the
same shape and differ only by a shift along $`x`$.

The fit needs no bins. Bins only show the fit against the data: the
cells of one sample are sorted by $`x`$ and cut into bins of equal
count, and each bin shows its share of missing cells. With $`n`$ cells
in a bin the share has a standard error of at most $`0.5 / \sqrt n`$; 10
bins of about 200 cells keep it below 0.04 while resolving the steep
part of the curve. Equal counts place the bins where the data are dense.
The figure below does this for S1.

![The cells of S1 (1816 proteins with an observation in their group) in
10 bins of equal count, about 182 cells each. Each bar spans the x range
of its bin; orange: the share of its cells that are missing (k / n,
label), grey: observed. Line: the fitted curve of S1, a + s_1 + b x,
from the one fit to all
samples.](LMImputeModels_files/figure-html/one-sample-bins-1.png)

The cells of S1 (1816 proteins with an observation in their group) in 10
bins of equal count, about 182 cells each. Each bar spans the x range of
its bin; orange: the share of its cells that are missing (k / n, label),
grey: observed. Line: the fitted curve of S1, a + s_1 + b x, from the
one fit to all samples.

The next figure shows the same for every sample, with points for the
bins. Next to each sample’s curve it draws, dashed, the curve of
`"detection"`, common to all samples. In the simulation S1 is censored
at a higher intensity and S5 loses more values at random; both curves
lie to the right of the others.

![The sample term of \`"tobit"\`, \`missing ~ x + sample\`. One panel
per sample (S1-S4 Ctrl, S5-S8 Trt). Points: the sample's share of
missing cells in 10 bins of equal count, as in the figure above. Solid:
the sample's fitted curve, the common slope shifted by s_j. Dashed:
\`"detection"\`, one curve for all
samples.](LMImputeModels_files/figure-html/sample-shift-1.png)

The sample term of `"tobit"`, `missing ~ x + sample`. One panel per
sample (S1-S4 Ctrl, S5-S8 Trt). Points: the sample’s share of missing
cells in 10 bins of equal count, as in the figure above. Solid: the
sample’s fitted curve, the common slope shifted by s_j. Dashed:
`"detection"`, one curve for all samples.

The sample term $`s_j`$ shifts the curve of each sample: a sample
measured less deeply loses values at higher intensity. A cell that is
not predictable enters the curve with $`x_{ij} = \text{LOD}`$ and gets
$`P_{ij} = 1`$ (section [Cells without a
prediction](#cells-without-a-prediction)).

The threshold $`t_j`$ is where the censoring probability of sample $`j`$
reaches one half:

``` math
\frac{\hat\pi_j(t_j) - \hat p_{0j}}{1 - \hat p_{0j}} = \frac12
\quad \Longleftrightarrow \quad
t_j = \frac{\operatorname{logit}\left(\hat p_{0j} + (1 - \hat p_{0j})/2\right) - \hat a - \hat s_j}{\hat b} ,
```

kept within $`[\min x, \max x]`$ over the predictable cells. Without
censoring, $`\hat b \approx 0`$ and $`t_j`$ runs far out of the data.
With $`\hat b`$ slightly negative it runs to $`-\infty`$, and the Tobit
value of the next section with it. The small $`P_{ij}`$ that the noise
in $`\hat p_{0j}`$ leaves would then still pull the fit far off.

`"tobit"` fits one curve per sample and removes each sample’s
$`\hat p_{0j}`$ (figure below). The curve of S1, censored deeper, and
its threshold lie higher. S5 loses only more at random, but its curve
moves as well: a logistic curve has no floor, so the sample term $`s_j`$
takes up part of the random loss, and removing $`\hat p_{0j}`$ does not
undo all of it. `"posterior"` fits the floor together with the curve
(right panel, section [The posterior of a missing
cell](#the-posterior-of-a-missing-cell)): S5’s random loss goes into its
$`p_{0j}`$, and its threshold falls back in line.

![Per-sample detection curves; points: the thresholds t_j, where the
censoring probability is 1/2. Left and middle: \`"tobit"\`, \`missing ~
x + sample\`, its missing rate and its weight P after removing each
sample's p0 (S5: 0.27, the others 0.04 to 0.08). Right: \`"posterior"\`,
the probit curve without its random-loss floor, which it fits along (S5:
p0 = 0.28, the others 0.05 to 0.07). Above the median threshold of the
other samples, \`"tobit"\` puts S1 1.0 and S5 0.6 higher,
\`"posterior"\` S1 0.9 and S5
-0.1.](LMImputeModels_files/figure-html/sample-curves-1.png)

Per-sample detection curves; points: the thresholds t_j, where the
censoring probability is 1/2. Left and middle: `"tobit"`,
`missing ~ x + sample`, its missing rate and its weight P after removing
each sample’s p0 (S5: 0.27, the others 0.04 to 0.08). Right:
`"posterior"`, the probit curve without its random-loss floor, which it
fits along (S5: p0 = 0.28, the others 0.05 to 0.07). Above the median
threshold of the other samples, `"tobit"` puts S1 1.0 and S5 0.6 higher,
`"posterior"` S1 0.9 and S5 -0.1.

## The Tobit value

`"tobit"` enters, in place of the detection value, the expected value of
a censored observation. The response is taken as normal around the
observed-data fit with the standard deviation of a typical observation,
$`y_{ij} \sim N(x_{ij}, \hat\sigma_{ci}^2)`$, and censored below the
threshold $`t_j`$ of its sample (section [Per-sample
curves](#per-sample-curves)):

``` math
v_{ij} = \operatorname{E}\left[y_{ij} \mid y_{ij} < t_j\right] = x_{ij} - \hat\sigma_{ci}\, \frac{\phi(\alpha_{ij})}{\Phi(\alpha_{ij})},
\qquad
\alpha_{ij} = \frac{t_j - x_{ij}}{\hat\sigma_{ci}} .
```

- $`t_j \gg x_{ij}`$: the threshold cuts off almost nothing,
  $`v_{ij} \to x_{ij}`$
- $`t_j \ll x_{ij}`$: only the lower tail is cut off, $`v_{ij} \to t_j`$
  from below
- $`\hat\sigma_{ci}`$ not finite ($`n_i \le p`$) or 0 (observed values
  the fit matches exactly): the median $`\hat\sigma_c`$ of the proteins
  with a positive one

A deeper-censored sample has a higher $`t_j`$, so its missing values
enter higher than those of the other samples. With one LOD for all
samples, they would enter below their true values and pull their group’s
mean down.

The first figure below shows the value of one cell, the second
$`v_{ij}`$ against $`x_{ij}`$. For most missing cells $`x_{ij}`$ lies
well above $`t_j`$, and $`v_{ij}`$ is close to $`t_j`$: the Tobit value
then acts as a per-sample LOD at the intensity where half the values are
censored.

![The Tobit value of one cell of S2. The response is normal around x =
20.75 with \$\sigma\$ = 0.3; censored below the sample's threshold t =
20.45 (shaded), its mean is v = 20.29. The LOD (19.65) is the value of
\`"rescue"\`.](LMImputeModels_files/figure-html/tobit-density-1.png)

The Tobit value of one cell of S2. The response is normal around x =
20.75 with $`\sigma`$ = 0.3; censored below the sample’s threshold t =
20.45 (shaded), its mean is v = 20.29. The LOD (19.65) is the value of
`"rescue"`.

![The Tobit value v against x, at the threshold t of S2, for two
residual standard deviations. Below t, v follows x; above t, v
approaches t from below, the closer the smaller \$\sigma\$. The LOD is
one value for all
cells.](LMImputeModels_files/figure-html/tobit-value-1.png)

The Tobit value v against x, at the threshold t of S2, for two residual
standard deviations. Below t, v follows x; above t, v approaches t from
below, the closer the smaller $`\sigma`$. The LOD is one value for all
cells.

`"tobit"` takes one step towards a censored-normal (Tobit) regression.
The full model would maximise, per protein,

``` math
\ell_i(\boldsymbol\beta, \sigma) = \sum_{j \in O_i} \log \frac{1}{\sigma} \phi\!\left(\frac{y_{ij} - \mathbf d_j^\top \boldsymbol\beta}{\sigma}\right) + \sum_{j \in M_i} \log \Phi\!\left(\frac{t_j - \mathbf d_j^\top \boldsymbol\beta}{\sigma}\right).
```

The one step takes $`x_{ij}`$ and $`\hat\sigma_{ci}`$ from the observed
values instead. Censoring biases the observed mean up and the observed
spread down, so the entered values stay somewhat high, and some of the
bias of the group means remains.

## The posterior of a missing cell

`"posterior"` replaces the weight read off a curve and the hard cut at
$`t_j`$ by the distribution of the missing response itself. Detection is
a probit curve with a random-loss floor per sample,

``` math
\Pr(m_{ij} = 1) = \pi_{ij} = p_{0j} + (1 - p_{0j})\, \Phi(\eta_{ij}), \qquad \eta_{ij} = a + s_j + b\, x_{ij},
```

fitted by maximum likelihood over all cells, $`p_{0j}`$ included. The
floor is part of the model, so the sample term $`s_j`$ no longer takes
up random loss (section [Per-sample curves](#per-sample-curves)).

Let the response be normal around the observed-data fit,
$`y_{ij} \sim N(x_{ij}, \hat\sigma_{ci}^2)`$, and let it be censored
with probability $`\Phi(\gamma_j + \delta\, y_{ij})`$. Integrated over
the response, that is a probit curve on $`x_{ij}`$ with slope
$`b = \delta / \sqrt{1 + \delta^2 \hat\sigma_{ci}^2}`$. So
$`\kappa_i = \hat\sigma_{ci} b`$, kept within $`[-1, 1]`$, says how
sharp the curve is on the scale of the protein’s noise:
$`|\kappa_i| \to 1`$ is a hard threshold, $`\kappa_i \to 0`$ a curve
much wider than the noise. With
$`\lambda_{ij} = \phi(\eta_{ij}) / \Phi(\eta_{ij})`$, a missing cell

- was censored, not lost at random, with probability
  $`\omega_{ij} = \dfrac{(1 - p_{0j})\, \Phi(\eta_{ij})}{p_{0j} + (1 - p_{0j})\, \Phi(\eta_{ij})}`$
  (reported as P)
- has the mean
  $`v_{ij} = \operatorname{E}[y_{ij} \mid \text{missing}] = x_{ij} + \omega_{ij}\, \hat\sigma_{ci}\, \kappa_i\, \lambda_{ij}`$
- has the variance
  $`\operatorname{Var}[y_{ij} \mid \text{missing}] = \hat\sigma_{ci}^2 \left[1 - f_{ij}\right]`$,
  with the information fraction
  $`f_{ij} = \omega_{ij}\, \kappa_i^2\, \lambda_{ij} \left(\eta_{ij} + \omega_{ij} \lambda_{ij}\right)`$

$`f_{ij}`$ is the share of a typical observation’s information that the
missing cell carries about the protein’s mean:
$`\partial v_{ij} / \partial x_{ij} = 1 - f_{ij}`$. The mixture can make
it negative; the cell then adds none.

The refit enters each missing cell at $`v_{ij}`$, as one typical
observation in the estimate (weight $`\bar w_i`$, a one-step EM update).
Its standard errors count the cell by its information,
$`\widehat{\operatorname{Var}}(\tilde{\boldsymbol\beta}_i) = \tilde\sigma_i^2 (\mathbf D_i^\top \mathbf W^f_i \mathbf D_i)^{-1}`$,
with weight $`f_{ij} \bar w_i`$ for missing rows. $`\tilde\sigma_i^2`$
is the residual sum of squares of the observed values over $`n_i - p`$:
the entered values add neither residual nor degrees of freedom. Cells
that are not predictable keep the LOD with weight 1: a group without
observations has no finite mean under this model, because losing all of
its values is most likely at a group mean of $`-\infty`$.

- Random loss ($`\omega_{ij} \to 0`$): $`v_{ij} = x_{ij}`$,
  $`f_{ij} = 0`$, the refit is the observed-data fit
- Soft curve ($`\kappa_i \to 0`$): $`v_{ij} \approx x_{ij}`$ and
  $`f_{ij} \approx 0`$ even for censored cells: losing a value at high
  intensity says little about it
- Hard curve ($`|\kappa_i| \to 1`$): just above $`t_j`$ the cell was
  most likely censored; it enters below $`x_{ij}`$, towards $`t_j`$, and
  carries up to half the information of an observation
- Far above $`t_j`$: a missing value was much more likely lost at random
  ($`\omega_{ij} \to 0`$); it stays at $`x_{ij}`$ without information,
  whatever the curve (figure below)

![The posterior of a missing cell against the distance of its
observed-data value x to the sample's threshold t, for a protein with
\$\hat\sigma_c\$ = 0.3, random loss p0 = 0.05 and three slopes
\$\kappa\$ of the detection curve. Left: how far the cell enters below
x; right: its information fraction f. A soft curve leaves the cell near
x with almost no information. A hard curve moves a cell just above t
towards t; far above t the random loss explains the missing value and
the cell stays at
x.](LMImputeModels_files/figure-html/posterior-moments-1.png)

The posterior of a missing cell against the distance of its
observed-data value x to the sample’s threshold t, for a protein with
$`\hat\sigma_c`$ = 0.3, random loss p0 = 0.05 and three slopes
$`\kappa`$ of the detection curve. Left: how far the cell enters below
x; right: its information fraction f. A soft curve leaves the cell near
x with almost no information. A hard curve moves a cell just above t
towards t; far above t the random loss explains the missing value and
the cell stays at x.

## The refit of one protein

The figure below shows the refit of one simulated protein with one
missing value, under `"detection"`, `"tobit"` and `"posterior"`. The
entered value moves its group’s mean by $`P_{ij}`$ times its distance to
the mean, divided by $`n_{ig} + P_{ij}`$. In the residual variance
$`\tilde\sigma_i^2`$ it adds $`P_{ij} \tilde r_{ij}^2`$ to the residual
sum of squares but no degree of freedom. The entered value lies below
the group’s observed values by construction, between the LOD and the
group mean or near $`t_j`$, so its residual is a shift rather than
noise, and $`\tilde\sigma_i`$ comes out larger than $`\hat\sigma_i`$.
`"posterior"` enters the value with weight 1 at its posterior mean,
which lies near $`x_{ij}`$ when the cell was more likely lost at random,
and leaves it out of $`\tilde\sigma_i`$.

![Refit of protein P0088, missing in S3. Black: observed values and the
observed-data fit. The missing value enters at (LOD + n mean) / (n + 1)
with P = 0.26 (\`"detection"\`, orange), at the Tobit value with P =
0.20 (\`"tobit"\`, blue), or at its posterior mean with weight 1 and
information f = 0.00 (\`"posterior"\`, green); the lines are the group
means of each fit. The residual r of the Tobit value adds \$P r^2\$ =
0.209 to the residual sum of squares of the observed values (0.430, 5
degrees of freedom): \$\tilde\sigma\$ = 0.36 against \$\hat\sigma\$ =
0.29. \`"posterior"\` counts the observed residuals only:
\$\tilde\sigma\$ =
0.29.](LMImputeModels_files/figure-html/refit-example-1.png)

Refit of protein P0088, missing in S3. Black: observed values and the
observed-data fit. The missing value enters at (LOD + n mean) / (n + 1)
with P = 0.26 (`"detection"`, orange), at the Tobit value with P = 0.20
(`"tobit"`, blue), or at its posterior mean with weight 1 and
information f = 0.00 (`"posterior"`, green); the lines are the group
means of each fit. The residual r of the Tobit value adds $`P r^2`$ =
0.209 to the residual sum of squares of the observed values (0.430, 5
degrees of freedom): $`\tilde\sigma`$ = 0.36 against $`\hat\sigma`$ =
0.29. `"posterior"` counts the observed residuals only: $`\tilde\sigma`$
= 0.29.

## Where the modes differ

The table sums up the modes, one step of the model per row. The
prolfquabenchmark tables name `"rescue"` `prolfqua_lm_impute` and every
other mode `prolfqua_lm_impute_` followed by its name; `"rescue_empty"`
runs only in the calibration simulation.

| step | `"rescue"` (default) | `"rescue_empty"` | `"detection"` | `"detection_p0_sample"` | `"tobit"` | `"posterior"` |
|----|----|----|----|----|----|----|
| proteins refitted | those whose observed-data fit fails | as `"rescue"` | every protein with missing values | as `"detection"` | as `"detection"` | as `"detection"` |
| missing values entered | all of the protein | only those of levels without observations | all | all | all | all |
| detection curve | none | none | logistic, `missing ~ x` | logistic, `missing ~ x` | logistic, `missing ~ x + sample` | probit on `x + sample` with a random-loss floor |
| random loss $`p_0`$ | none | none | one, from the top quarter of $`x`$ | per sample, from the top quarter of $`x`$ | per sample, from the top quarter of $`x`$ | per sample, fitted with the curve |
| value $`v_{ij}`$ | LOD | LOD | $`(\text{LOD} + n_{ig} \bar y_{ig}) / (n_{ig} + 1)`$ | as `"detection"` | Tobit value: mean below the sample’s threshold $`t_j`$ | posterior mean $`\operatorname{E}[y_{ij} \mid \text{missing}]`$ |
| weight in the estimate | 1 | 1 | $`P_{ij}`$ from the curve | $`P_{ij}`$ from the curve | $`P_{ij}`$ from the curve | 1 |
| weight in the standard errors | 1 | 1 | $`P_{ij}`$ | $`P_{ij}`$ | $`P_{ij}`$ | information $`f_{ij}`$ |
| residual variance $`\tilde\sigma_i^2`$ | borrowed from the other proteins | borrowed | refit residuals, missing rows weighted by $`P_{ij}`$ | as `"detection"` | as `"detection"` | observed residuals only |
| LOD term $`\tau_i^2 \mathbf u_i \mathbf u_i^\top`$ | yes | yes | on the LOD’s share $`1 / (n_{ig} + 1)`$ of each value | as `"detection"` | no | no |
| contrasts the observed-data fit tests | from that fit, as in `lm` | from that fit, as in `lm` | from the refit | from the refit | from the refit | from the refit |

From one mode to the next:

- `"rescue"` to `"rescue_empty"`: missing values entered; a partly
  observed group of a refitted protein keeps its missing values out
- `"rescue"` to `"detection"`: every protein with missing values is
  refitted, not only failed fits; each missing value enters between the
  LOD and its group’s observed mean, with weight $`P_{ij}`$; the
  variance comes from the refit, not from the other proteins
- `"detection"` to `"detection_p0_sample"`: random loss only, one
  $`p_0`$ or one per sample
- `"detection_p0_sample"` to `"tobit"`: the curve gains the sample term;
  the value is the Tobit value instead of the detection value, and
  carries no LOD term
- `"tobit"` to `"posterior"`: probit curve with the random-loss floor
  fitted along; the value is the posterior mean; the missing value
  counts as one observation in the estimate, by its information in the
  standard errors, and not in the residual variance

## Changes by version

Every change since prolfqua 1.13.0 that can move a result of the
prolfquabenchmark methods, newest first; new modes the benchmark does
not run (`"rescue_empty"`, 1.29.0) and changes to output that is not
scored are left out. The prolfquabenchmark article [Score
history](https://prolfqua.github.io/prolfquabenchmark/vignettes/Score_history.html)
shows for each change how the true positives and the false discovery
proportion at an FDR of 5%, 10% and 25% moved.

### 1.35.3: detection tests with a dispersion of 0

`binomial_nested`, `binomial_firth_nested`, `hurdle_nested`; proteins
with the same number of detected peptides in all samples of each group,
whose Pearson dispersion $`\hat\phi_i`$ is 0 up to rounding.

- Before: the moderated standard error of contrast $`\mathbf c`$ was
  $`\sqrt{\widehat{\operatorname{Var}}(\mathbf c^\top \hat{\boldsymbol\beta}_i) \, \tilde\phi_i / \hat\phi_i}`$
  with the posterior dispersion $`\tilde\phi_i \ge 1`$. With
  $`\hat\phi_i`$ exactly 0 this is $`0/0`$: no standard error, p-value
  or FDR, and `hurdle_nested` used the intensity p-value alone
- Now:
  $`\sqrt{\tilde\phi_i \, \mathbf c^\top (\mathbf X^\top \mathbf W_i \mathbf X)^{-1} \mathbf c}`$
  with the weights $`\mathbf W_i`$ of the binomial fit, the same value
  for $`\hat\phi_i > 0`$ and defined for $`\hat\phi_i = 0`$

### 1.35.2: refits, weights and constant responses in the limma methods

`limma`, `limma_voom`, `limma_impute`, `limma_voom_impute`; `lm_impute`
with `"tobit"` and with `borrow_method = "vcov"`.

- Refits of features identified by two columns, e.g. protein and site:
  before, one refit of a protein set $`d_i = 0`$ in the moderation for
  all its sites; now only for the refitted site
- Contrasts of `limma_impute` and `limma_voom_impute` that no observed
  value enters,
  $`\mathbf c^\top (\mathbf D^\top \mathbf W_i \mathbf D)^{-1} \mathbf D_{O_i}^\top \mathbf W_{O_i} = \mathbf 0`$:
  before, estimate 0 and $`p = 1`$; now not estimated, as in `lm_impute`
  since [1.33.0](#change-1-33-0)
- A weight column that is not a value column of the configuration:
  before, $`w_{ij}`$ was the first weight of sample $`j`$ for every
  protein; now the weight of the observation
- The trend of `limma_voom`, the lowess of $`\sqrt{\hat\sigma_i}`$ on
  the mean abundance: before, on every protein with a residual standard
  deviation; now without those of a constant response, whose
  $`\hat\sigma_i`$ is rounding noise. Without a trend, the weights are
  $`w_{ij}`$ alone
- The median $`\hat\sigma`$ that `limma_impute` and `"tobit"` borrow:
  before, over $`\hat\sigma_i > 0`$, which a constant response passes
  with about $`10^{-15}`$; now over
  $`\hat\sigma_i > \sqrt{\varepsilon} \max(1, |\bar y_i|)`$,
  $`\varepsilon`$ the machine precision
- `borrow_method = "vcov"`, a coefficient that no lending protein has:
  before, its variance and covariances were left out; now
  $`\tilde\sigma^2 (\mathbf D_i^\top \mathbf W_i \mathbf D_i)^{-1}`$
  with the borrowed $`\tilde\sigma`$

### 1.35.1: values with weight 0 or without weight

Every `lm_impute` mode, `limma_impute`, `limma_voom_impute`; only data
with such weights, e.g. proteins aggregated by limpa, whose imputed
values have weight 0 (no peptides).

- Before: a value $`y_{ij}`$ with $`w_{ij} = 0`$ counted as observed: it
  entered the LOD, its group did not count as empty, and the weight of a
  typical observation $`1 / \operatorname{mean}_j(1 / w_{ij})`$ of
  protein $`i`$ was 0, so its missing values entered with weight 0
- Now: $`y_{ij}`$ with $`w_{ij} = 0`$ or without weight is a missing
  value, in the LOD, the detection curve and the refit

### 1.33.3: median polish without peptides seen in one sample

Every method on protein abundances that prolfqua aggregates from
peptides by median polish, `hurdle_nested`.

- Before: the median polish of protein $`i`$ used every observed
  peptide. A peptide observed in one sample $`j`$ has residual 0 after
  the row sweep, which pulls the column effect of $`j`$ towards 0, and a
  sample with only such peptides got the protein’s overall level
  $`\hat\mu_i`$, whatever its peptides
- Now: the values of peptides observed in one sample are left out,
  unless protein $`i`$ is observed in one sample only; a sample with
  only such peptides has no value of protein $`i`$, a missing value for
  the models

### 1.33.2: a protein with a residual SD of 0 borrows it

Every `lm_impute` mode, `hurdle_nested`, `rfit_impute`.

- Before: $`\hat\sigma_i = 0`$ (observed values the fit matches exactly,
  e.g. median polish giving the same value to every sample whose
  peptides no other sample shares) left the protein’s contrasts without
  standard error, statistic and p-value. This applied to the
  observed-data fit a protein keeps (in `"rescue"` and `"rescue_empty"`
  every protein not rescued, in the other modes the proteins without
  missing values), to the observed-data fit of a rescued protein, from
  which the contrasts it tests come (with all observed values equal,
  $`0/0`$ sent them to the refit), and to a refit of the curve modes
  whose observed values it matches exactly
- Now: $`\tilde\sigma_i`$ is borrowed as for a refit with fewer than 2
  residual degrees of freedom, the median $`\hat\sigma`$ of the
  observed-data fits with more than 1; moderated, the protein’s variance
  is the prior $`s_0^2`$ on $`d_0`$ degrees of freedom, and it stays out
  of the prior estimate

### 1.33.1: Tobit value of a protein with a residual SD of 0

`lm_impute` with `"tobit"`.

- Before: $`\hat\sigma_{ci} = 0`$ (observed values the fit matches
  exactly, e.g. the same median-polished value in every sample) gave
  $`\alpha_{ij} = \pm\infty`$; $`v_{ij} = x_{ij}`$ where
  $`t_j > x_{ij}`$, and not a number where $`t_j < x_{ij}`$, which
  dropped the cell from the refit and stopped the fit
- Now: $`\hat\sigma_{ci}`$ is the median $`\hat\sigma_c`$ of the
  proteins with a positive one, as where $`\hat\sigma_{ci}`$ is not
  finite

### 1.33.0: rescued proteins keep their observed contrasts; contrasts without observed values

`lm_impute` with `"rescue"` and `"rescue_empty"`, `hurdle_nested`,
`rfit_impute`: contrasts of a rescued protein. Every `lm_impute` mode,
`hurdle_nested` and `rfit_impute`: contrasts without observed values.

- Contrasts of a rescued protein that its observed-data fit estimates
  and tests: before, $`\mathbf c^\top \tilde{\boldsymbol\beta}_i`$ from
  the refit with every missing value at the LOD and $`\tilde\sigma_i`$
  borrowed, moderated to the prior $`s_0^2`$ on $`d_0`$ degrees of
  freedom; now $`\mathbf c^\top \hat{\boldsymbol\beta}_i`$ of the
  observed-data fit with $`\hat\sigma_i`$ on $`n_i - p`$ degrees of
  freedom, as in `lm`. Contrasts with a group without observations, and
  those the observed-data fit cannot test, still come from the refit
- Contrasts that no observed value enters,
  $`\mathbf c^\top (\mathbf D_i^\top \mathbf W_i \mathbf D_i)^{-1} \mathbf D_{O_i}^\top \mathbf W_{O_i} = \mathbf 0`$:
  before, reported with estimate 0 (two groups both at the LOD); now not
  estimated, and `get_missing()` lists them

### 1.32.0: the detection value

`lm_impute` with `"detection"` and `"detection_p0_sample"`.

- Before: $`v_{ij} = \text{LOD}`$
- Now: $`v_{ij} = (\text{LOD} + n_{ig} \bar y_{ig}) / (n_{ig} + 1)`$,
  the LOD in a group without observations; the LOD term covers the LOD’s
  share $`1 / (n_{ig} + 1)`$ of each value

### 1.31.0: the LOD term per protein

`lm_impute` in every mode; `rfit_impute`.

- Before: $`\tau_i = \tau`$, the spread of the values the LOD comes from
- Now: $`\tau_i = \sqrt{\tau\, \hat\sigma^{O}_{ci}}`$, with
  $`\hat\sigma^{O}_{ci}`$ the residual standard deviation of a typical
  observation of protein $`i`$

### 1.24.6: the rescue’s write-back

`lm_impute` with `"rescue"`; `rfit_impute`. When the refit of the last
rescued protein failed, the refits were assigned to the rescued proteins
in turn, so a protein could report another protein’s fit. Each refit now
goes to its own protein; no formula changes.

### 1.24.0: zeros in detection models, limpa’s slope

`hurdle_nested`; `limpa_nested`.

- A zero intensity on untransformed data counts as not detected in the
  detection part, as the log transforms read it; before, as detected
- `limpa_nested` no longer takes `dpc_slope`; limpa estimates the
  detection probability curve itself

### 1.23.0: limma contrasts from the design, the voom trend

`limma`, `deqms`, `deqms_voom`, `limpa` and `limpa_nested` (contrasts);
`deqms_voom` (trend).

- Contrasts: before, the linear functions $`\mathbf L`$ came from the
  data of the first complete protein, or of the protein with the fewest
  missing values; a contrast of a group that protein missed was not
  computed. Now $`\mathbf L`$ comes from the design.
- Trend: the lowess of $`\sqrt{\hat\sigma_i}`$ on the mean abundance is
  fitted on the proteins with a residual standard deviation; before,
  proteins without residual degrees of freedom entered it as `NA`.

### 1.22.0: `lmer_nested` without moderation

`lmer_nested`.

- Before: the moderation added limma’s prior degrees of freedom $`d_0`$
  to the Satterthwaite degrees of freedom $`\nu_i`$, $`t`$ on
  $`\nu_i + d_0`$
- Now: lmerTest’s Satterthwaite test as it is, $`t`$ on $`\nu_i`$

### 1.21.0: pooled degrees of freedom of the moderation

`limma`, `deqms`, `deqms_voom`, `limpa` and `limpa_nested`. limma caps
the total degrees of freedom $`d_0 + d_i`$ by the pooled residual
degrees of freedom. A protein without residual variance stays out of the
prior and now also out of the pool; before, its $`d_i`$ still counted
towards the cap. With a large prior, p-values changed in the fourth
significant digit.

### 1.20.0: the LOD term, borrowed variance, rescue weight

`lm_impute` in every mode; `hurdle_nested`.

- LOD term: before,
  $`\widehat{\operatorname{Var}}(\tilde{\boldsymbol\beta}_i) = \tilde\sigma_i^2 (\mathbf D_i^\top \mathbf W_i \mathbf D_i)^{-1}`$;
  now $`+\, \tau^2 \mathbf u_i \mathbf u_i^\top`$, added after the
  moderation
- Borrowed $`\tilde\sigma_i`$: before, it entered the moderation and the
  estimate of the prior with its degrees of freedom; now with none, so
  its moderated variance is the prior $`s_0^2`$ on $`d_0`$ degrees of
  freedom
- Rescue weight: before, a value entered at the LOD had weight 1; now
  $`\bar w_i`$, the weight of a typical observation

### 1.19.0: level means from the reference grid

Every method’s contrasts. A level mean averaged the factor combinations
observed in one protein’s fit, and the first protein with all
coefficients gave the weights to every protein; now the weights come
from the design rows of every combination of the fit’s factor levels.
One-factor designs, such as those of the benchmark datasets, do not
change.

### 1.17.1: observed values below the LOD stay

`lm_impute` with `"rescue"`; `hurdle_nested`.

- Before: in a refitted protein,
  $`y_{ij} \leftarrow \max(y_{ij}, \text{LOD})`$ for observed values
- Now: observed values enter unchanged; only missing values are filled

### 1.17.0: `"posterior"`, weight of a typical observation

`lm_impute` with `"detection"`, `"detection_p0_sample"` and `"tobit"`;
`"posterior"` is new (section [The posterior of a missing
cell](#the-posterior-of-a-missing-cell)).

- Weight: before, a missing value counted $`P_{ij}`$ observations of
  weight 1; now $`P_{ij} \bar w_i`$
- Tobit value: before, with $`\hat\sigma_i`$ per unit weight; now with
  $`\hat\sigma_{ci} = \hat\sigma_i / \sqrt{\bar w_i}`$

### 1.16.0: `"tobit"` and `"detection_p0_sample"`

New modes (sections [The detection curve](#the-detection-curve) and [The
Tobit value](#the-tobit-value)). `"detection_sample"`, a curve with a
sample term, $`p_0`$ per sample and the value LOD, is removed.

### 1.15.0: random loss out of the weight

`lm_impute` with `"detection"`.

- Before: $`P_{ij} = \hat\pi_{ij}`$
- Now:
  $`P_{ij} = \max\left(0, (\hat\pi_{ij} - \hat p_0) / (1 - \hat p_0)\right)`$,
  with $`\hat p_0`$ the missing rate of the top quarter of $`x`$

### 1.14.0: the LOD rule

`lm_impute` in every mode; `hurdle_nested`.

- Before: the median of the observed values of the groups seen once
- Now: the 10% quantile of at least 100 values from the groups seen in
  at most half of their samples, the rarest first (section [The limit of
  detection (LOD)](#the-limit-of-detection-lod))

### 1.13.0: `lod_weight`

`lm_impute`. `"rescue"`, the default, keeps the earlier results.
`"detection"` is new: every protein with missing values is refitted,
each missing value at the LOD with weight $`P_{ij} = \hat\pi_{ij}`$ from
the logistic curve `missing ~ x`.
