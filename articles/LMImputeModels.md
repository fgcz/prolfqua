# lm_impute: the models for missing values

## Purpose

`lm_impute` fits one linear model per protein. Its parameter
`lod_weight` sets which proteins get missing values entered into that
model, with which weight and at which value. This vignette states the
models. The simulation that compares them is in the prolfquabenchmark
article [Simulated
missingness](https://prolfqua.github.io/prolfquabenchmark/vignettes/Missingness_simulation.html).

The figures compute the formulas of this vignette on one simulated
dataset: 2000 proteins, two groups of four samples (Ctrl: S1-S4, Trt:
S5-S8), 20% of the proteins differ by a log2 fold change of 1. Every
sample censors values at low intensity, half of them at 20.5, and loses
5% of its values at random. S1 is censored deeper, half at 21.5; S5
loses 25% at random.

## Where the modes differ

Each row of the table is one step of the model; read it across to see
which modes share that step. The prolfquabenchmark tables name
`"rescue"` `prolfqua_lm_impute` and every other mode
`prolfqua_lm_impute_` followed by its name; `"rescue_empty"` runs only
in the calibration simulation.

| step | `"rescue"` (default) | `"rescue_empty"` | `"detection"` | `"detection_p0_sample"` | `"tobit"` | `"posterior"` |
|----|----|----|----|----|----|----|
| proteins refitted | those whose observed-data fit fails | as `"rescue"` | every protein with missing values | as `"detection"` | as `"detection"` | as `"detection"` |
| missing values entered | all of the protein | only those of levels without observations | all | all | all | all |
| detection curve | none | none | logistic, `missing ~ x` | logistic, `missing ~ x` | logistic, `missing ~ x + sample` | probit on `x + sample` with a random-loss floor |
| random loss $`p_0`$ | none | none | one, from the top quarter of $`x`$ | per sample, from the top quarter of $`x`$ | per sample, from the top quarter of $`x`$ | per sample, fitted with the curve |
| value $`v_{ij}`$ | LOD | LOD | $`(\text{LOD} + N_{ig} \bar y_{ig}) / (N_{ig} + 1)`$ | as `"detection"` | Tobit value: mean below the sample’s threshold $`t_j`$ | posterior mean $`\operatorname{E}[y_{ij} \mid \text{missing}]`$ |
| weight in the estimate | 1 | 1 | $`P_{ij}`$ from the curve | $`P_{ij}`$ from the curve | $`P_{ij}`$ from the curve | 1 |
| weight in the standard errors | 1 | 1 | $`P_{ij}`$ | $`P_{ij}`$ | $`P_{ij}`$ | information $`f_{ij}`$ |
| residual variance $`\tilde\sigma_i^2`$ | borrowed from the other proteins | borrowed | refit residuals, missing rows weighted by $`P_{ij}`$ | as `"detection"` | as `"detection"` | observed residuals only |
| LOD term $`\tau_i^2 \mathbf a_i \mathbf a_i^\top`$ | yes | yes | on the LOD’s share $`1 / (N_{ig} + 1)`$ of each value | as `"detection"` | no | no |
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

The columns of the curve modes hold for *predictable* cells, those of a
protein whose observed-data fit estimates every coefficient and of a
group with observations. Every other missing cell, in a group without
observations or in a protein whose fit fails, enters in all curve modes
with weight 1 everywhere and with the LOD term, at the LOD, or at
$`(\text{LOD} + N_{ig} \bar y_{ig}) / (N_{ig} + 1)`$ in `"detection"`
and `"detection_p0_sample"`. $`N_{ig}`$ and $`\bar y_{ig}`$ are the
number and mean of the observed values of protein $`i`$ in the group
$`g`$ of the missing cell, a combination of factor levels as for the
LOD; with $`N_{ig} = 0`$ the value is the LOD. The LOD term, with
$`\tau_i = \sqrt{\tau\, s_i}`$, is derived in the section *The refit*.

The mode is set in the method list:

``` r
build_contrast_analysis(lfqdata, "~ group_", contrasts, method = list(name = "lm_impute", lod_weight = "tobit"))
```

## Notation

- $`i`$: protein; $`j`$: sample; $`y_{ij}`$: response (log2 intensity)
- $`O_i`$, $`M_i`$: samples in which protein $`i`$ is observed or
  missing; $`n_i = |O_i|`$
- $`\mathbf d_j`$: row of sample $`j`$ in the design matrix of the model
  formula (e.g. `~ group_`); $`p`$: number of coefficients
- $`w_{ij}`$: observation weight, by default the number of peptides
  (`nr_children`); an observation of weight $`w_{ij}`$ has variance
  $`\sigma_i^2 / w_{ij}`$
- $`\bar w_i = n_i / \sum_{j \in O_i} w_{ij}^{-1}`$: weight of a typical
  observation of protein $`i`$, the harmonic mean of its observed
  weights; $`\bar w_i = 1`$ without weights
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

## The refit

A protein that is refitted gets one row per missing cell, with value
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
$`\tau_i = \sqrt{\tau\, s_i}`$: the geometric mean of the dataset’s
$`\tau`$ and $`s_i`$, the residual standard deviation of a typical
observation of the protein, from its observed values regressed on the
refit’s design. A protein whose observations vary little gets a smaller
$`\tau_i`$. Without residual degrees of freedom among the observed
values, $`s_i`$ is the standard deviation the refit’s variance uses,
$`\tilde\sigma_i / \sqrt{\bar w_i}`$. The coefficients move by
$`\mathbf a_i`$ per unit shift of the LOD, the weighted least-squares
fit of the refit’s design on the LOD’s share of each row’s value (1 at
the LOD, $`1 / (N_{ig} + 1)`$ for the detection value, 0 for observed
rows), so their covariance gains a term:

``` math
\widehat{\operatorname{Var}}(\tilde{\boldsymbol\beta}_i) = \tilde\sigma_i^2 \left(\mathbf D_i^\top \mathbf W_i \mathbf D_i\right)^{-1} + \tau_i^2\, \mathbf a_i \mathbf a_i^\top .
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
term $`\tau_i^2 (\mathbf c^\top \mathbf a_i)^2`$ is added after the
moderation, unchanged. A borrowed $`\tilde\sigma_i`$ has no degrees of
freedom of its own: its moderated variance is the prior, with the
prior’s degrees of freedom, and it does not enter the estimate of the
prior. `limma_impute` and `limma_voom_impute` do the same, with the
dataset’s $`\tau`$ in place of $`\tau_i`$.

## rescue

Only proteins whose observed-data fit fails are refitted, with

``` math
P_{ij} = 1, \qquad v_{ij} = \text{LOD},
```

while observed values stay as they are, also below the LOD. The variance
is always borrowed as above. The refit serves only the contrasts that
need it: a contrast the protein’s observed-data fit estimates and tests,
e.g. between two observed groups with residual degrees of freedom, comes
from that fit, with $`\hat\sigma_i`$ and its degrees of freedom, as in
`lm`. All other proteins keep their observed-data fit, so their missing
values are left out.

## The detection curve

The modes `"detection"`, `"detection_p0_sample"` and `"tobit"` refit
every protein with missing values. The weight comes from a logistic
regression of missingness $`m_{ij}`$ over all cells. `"detection"` and
`"detection_p0_sample"` fit

``` math
\operatorname{logit} \pi(x_{ij}) = a + b\, x_{ij} ,
```

`"tobit"` fits a curve per sample,

``` math
\operatorname{logit} \pi_j(x_{ij}) = a + b\, x_{ij} + s_j .
```

The sample term $`s_j`$ shifts the curve of each sample: a sample
measured less deeply loses values at higher intensity. A cell that is
not predictable enters the curve with $`x_{ij} = \text{LOD}`$ and gets
$`P_{ij} = 1`$ and the value of a cell without a prediction (section
[Where the modes differ](#where-the-modes-differ)).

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
P_{ij} = \max\left(0,\ \frac{\hat\pi(x_{ij}) - \hat p_0}{1 - \hat p_0}\right).
```

With random loss only, $`\hat\pi \approx \hat p_0`$ and
$`P_{ij} \approx 0`$: the refit is the observed-data fit. With censoring
only, $`\hat p_0 \approx 0`$ and $`P_{ij} = \hat\pi(x_{ij})`$.

The figure below shows the curve of `"detection"` on the simulated data.
Above $`x \approx`$ 23.2, the top quarter, the missing rate is the
random loss $`\hat p_0 =`$ 0.08; the weight $`P`$ removes it and reaches
0 where the curve meets $`\hat p_0`$.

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

`"detection"` and `"detection_p0_sample"` enter a missing value at
$`v_{ij} = (\text{LOD} + N_{ig} \bar y_{ig}) / (N_{ig} + 1)`$: the LOD
counts as one more value of the cell’s group, so the value lies between
the LOD and the group’s observed mean, and at the LOD where the group
has no observations. `"tobit"` enters the expected value of a censored
observation instead. The response is taken as normal around the
observed-data fit with the standard deviation of a typical observation,
$`y_{ij} \sim N(x_{ij}, \hat\sigma_{ci}^2)`$, and censored below the
threshold $`t_j`$ of its sample:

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

The threshold $`t_j`$ is where the censoring probability of sample $`j`$
reaches one half:

``` math
\frac{\hat\pi_j(t_j) - \hat p_{0j}}{1 - \hat p_{0j}} = \frac12
\quad \Longleftrightarrow \quad
t_j = \frac{\operatorname{logit}\left(\hat p_{0j} + (1 - \hat p_{0j})/2\right) - \hat a - \hat s_j}{\hat b} ,
```

kept within $`[\min x, \max x]`$ over the predictable cells. Without
censoring, $`\hat b \approx 0`$ and $`t_j`$ runs far out of the data.
With $`\hat b`$ slightly negative it runs to $`-\infty`$, and $`v_{ij}`$
with it. The small $`P_{ij}`$ that the noise in $`\hat p_{0j}`$ leaves
would then still pull the fit far off.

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
\pi_j(x_{ij}) = p_{0j} + (1 - p_{0j})\, \Phi(\eta_{ij}), \qquad \eta_{ij} = a + s_j + b\, x_{ij},
```

fitted by maximum likelihood over all cells, $`p_{0j}`$ included. The
floor is part of the model, so the sample term $`s_j`$ no longer takes
up random loss (per-sample curves in [Random loss](#random-loss)).

Let the response be normal around the observed-data fit,
$`y_{ij} \sim N(x_{ij}, \hat\sigma_{ci}^2)`$, and let it be censored
with probability $`\Phi(c_j + d\, y_{ij})`$. Integrated over the
response, that is a probit curve on $`x_{ij}`$ with slope
$`b = d / \sqrt{1 + d^2 \hat\sigma_{ci}^2}`$. So
$`k_i = \hat\sigma_{ci} b`$, kept within $`[-1, 1]`$, says how sharp the
curve is on the scale of the protein’s noise: $`|k_i| \to 1`$ is a hard
threshold, $`k_i \to 0`$ a curve much wider than the noise. With
$`\lambda_{ij} = \phi(\eta_{ij}) / \Phi(\eta_{ij})`$, a missing cell

- was censored, not lost at random, with probability
  $`w_{ij} = \dfrac{(1 - p_{0j})\, \Phi(\eta_{ij})}{p_{0j} + (1 - p_{0j})\, \Phi(\eta_{ij})}`$
  (reported as P)
- has the mean
  $`v_{ij} = \operatorname{E}[y_{ij} \mid \text{missing}] = x_{ij} + w_{ij}\, \hat\sigma_{ci}\, k_i\, \lambda_{ij}`$
- has the variance
  $`\operatorname{Var}[y_{ij} \mid \text{missing}] = \hat\sigma_{ci}^2 \left[1 - f_{ij}\right]`$,
  with the information fraction
  $`f_{ij} = w_{ij}\, k_i^2\, \lambda_{ij} \left(\eta_{ij} + w_{ij} \lambda_{ij}\right)`$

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
its values is most likely at $`\mu \to -\infty`$.

- Random loss ($`w_{ij} \to 0`$): $`v_{ij} = x_{ij}`$, $`f_{ij} = 0`$,
  the refit is the observed-data fit
- Soft curve ($`k_i \to 0`$): $`v_{ij} \approx x_{ij}`$ and
  $`f_{ij} \approx 0`$ even for censored cells: losing a value at high
  intensity says little about it
- Hard curve ($`|k_i| \to 1`$): just above $`t_j`$ the cell was most
  likely censored; it enters below $`x_{ij}`$, towards $`t_j`$, and
  carries up to half the information of an observation
- Far above $`t_j`$: a missing value was much more likely lost at random
  ($`w_{ij} \to 0`$); it stays at $`x_{ij}`$ without information,
  whatever the curve (figure below)

![The posterior of a missing cell against the distance of its
observed-data value x to the sample's threshold t, for a protein with
\$\hat\sigma_c\$ = 0.3, random loss p0 = 0.05 and three slopes k of the
detection curve. Left: how far the cell enters below x; right: its
information fraction f. A soft curve leaves the cell near x with almost
no information. A hard curve moves a cell just above t towards t; far
above t the random loss explains the missing value and the cell stays at
x.](LMImputeModels_files/figure-html/posterior-moments-1.png)

The posterior of a missing cell against the distance of its
observed-data value x to the sample’s threshold t, for a protein with
$`\hat\sigma_c`$ = 0.3, random loss p0 = 0.05 and three slopes k of the
detection curve. Left: how far the cell enters below x; right: its
information fraction f. A soft curve leaves the cell near x with almost
no information. A hard curve moves a cell just above t towards t; far
above t the random loss explains the missing value and the cell stays at
x.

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
observed-data fit. The missing value enters at (LOD + N mean) / (N + 1)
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
observed-data fit. The missing value enters at (LOD + N mean) / (N + 1)
with P = 0.26 (`"detection"`, orange), at the Tobit value with P = 0.20
(`"tobit"`, blue), or at its posterior mean with weight 1 and
information f = 0.00 (`"posterior"`, green); the lines are the group
means of each fit. The residual r of the Tobit value adds $`P r^2`$ =
0.209 to the residual sum of squares of the observed values (0.430, 5
degrees of freedom): $`\tilde\sigma`$ = 0.36 against $`\hat\sigma`$ =
0.29. `"posterior"` counts the observed residuals only: $`\tilde\sigma`$
= 0.29.

## Changes by version

Every change since prolfqua 1.13.0 that can move a result of the
prolfquabenchmark methods, newest first; new modes the benchmark does
not run (`"rescue_empty"`, 1.29.0) and changes to output that is not
scored are left out. The prolfquabenchmark article [Score
history](https://prolfqua.github.io/prolfquabenchmark/vignettes/Score_history.html)
shows for each change how the true positives and the false discovery
proportion at an FDR of 5%, 10% and 25% moved.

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
- Now: $`v_{ij} = (\text{LOD} + N_{ig} \bar y_{ig}) / (N_{ig} + 1)`$,
  the LOD in a group without observations; the LOD term covers the LOD’s
  share $`1 / (N_{ig} + 1)`$ of each value

### 1.31.0: the LOD term per protein

`lm_impute` in every mode; `rfit_impute`.

- Before: $`\tau_i = \tau`$, the spread of the values the LOD comes from
- Now: $`\tau_i = \sqrt{\tau\, s_i}`$, with $`s_i`$ the residual
  standard deviation of a typical observation of protein $`i`$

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
  now $`+\, \tau^2 \mathbf a_i \mathbf a_i^\top`$, added after the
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

- Before: $`P_{ij} = \hat\pi(x_{ij})`$
- Now:
  $`P_{ij} = \max\left(0, (\hat\pi(x_{ij}) - \hat p_0) / (1 - \hat p_0)\right)`$,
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
each missing value at the LOD with weight $`P_{ij} = \hat\pi(x_{ij})`$
from the logistic curve `missing ~ x`.
