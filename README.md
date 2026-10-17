# D-EEG — Heterogeneity of brain dynamics in genetic and psychiatric conditions

Project page and interactive normative EEG charts.

- Paper page: <https://dub21.github.io/D-EEG/>
- Interactive charts: <https://dub21.github.io/D-EEG/charts.html>

## Interactive charts

`charts.html` serves normative trajectories for **20 whole-brain EEG measures** and
places new subjects on them: periodic power, connectivity (wPLI) and permutation entropy
on five frequency bands, plus the aperiodic exponent and offset and the three alpha-peak
parameters.

Regional trajectories (68 Desikan-Killiany regions) are served by the charts and the maps;
per-region diagnostics are not shown. Column names are `<region>_<measure>`, for example
`bankssts_lh_alpha_periodic`; the page lists them under "Available measures".

Everything runs in the browser. There is no server, no external library, and **no data
is ever uploaded** — a subject's values are read locally and discarded when the page
closes.

### Getting the z-scores

Everything is computed in your browser and downloaded from it. A file with one row per subject
gives a **Download z-scores (CSV)** button: one row per subject, with `age`, `sex`, your
`true`/`false` columns and one `<measure>_zscore` column per recognised measure, using the
adjustment to your site when "Adjusted to my site" is on. The table of subjects typed under the chart has its own download.

### Recalibrating to your own site

The Reference block of `charts.html` ("Adjusted to my site") estimates, from the controls of your file (a `true`/`false` column such as `control`), a shift
in mu and in log(sigma) per measure and applies it to the curves, scores and maps. The age
curve, sex effect and shape (nu, tau) stay as published. The estimate is a maximum a
posteriori under the SHASHo2 likelihood, shrunk toward the average site by the spread of the
training sites, so a small control sample moves the curves little. Where the model stores no
site spread for sigma (regional models, or a spread near zero), only mu is shifted.

`tools/recalibrate_site.py` does the same offline, and can also score subjects:

```
python tools/recalibrate_site.py --controls my_controls.csv --out site_offsets.csv
python tools/recalibrate_site.py --controls my_controls.csv --score my_subjects.csv --out site_offsets.csv
```

Input is one row per control with `age`, `sex` (M/F) and one column per measure named like
the models, whole-brain or regional (the same format as the subjects in `charts.html`). The
script also accepts `marker,value,age,sex`, one row per control and measure. Check `z_mean_after` (about 0) and
`z_sd_after` (about 1) in the output. Use controls from the same acquisition and
preprocessing as the rest of your data. A simulated example is in
`static/examples/example_controls.csv`.

### Placing your own data

One CSV, one row per subject: `age`, `sex` (M/F), then one column per measure with the raw
value, whole-brain or regional. Optional: a `true`/`false` column per diagnosis or group
(for example `ASD`, `control`).

```
age,sex,exponent_mean,offset_mean,ASD,control
27.3,F,1.36,-25.78,true,false
36.5,M,0.73,-24.35,false,true
```

Marker names are the model's own; the full list is in
[`static/data/normative/manifest.json`](static/data/normative/manifest.json).
The page returns z-scores for every subject and measure, and draws the group maps.
An example with 68 regions is in `static/examples/example_roi.csv`.

**Your features must come from the same pipeline as the reference cohort**
([PPSPrep](https://github.com/ppsp-team/PPSPrep) for preprocessing,
[Markers](https://github.com/Dub21/Markers) for feature extraction), with the settings
described in the paper: 2-second epochs, eLORETA source reconstruction, Desikan-Killiany
parcellation. A different epoch length, reference, or unit convention will still produce
plausible-looking z-scores that are wrong. The page does not currently check this.

## Normative models

Fitted with [PyNM](https://github.com/ppsp-team/PyNM) over R's GAMLSS, family
**SHASHo2** (four parameters: location, scale, skewness, kurtosis):

```
mu    ~ ps(age) + as.factor(female_bin) + random(as.factor(Unique_Site_ID))
sigma ~ age + as.factor(female_bin) + random(as.factor(Unique_Site_ID))
nu    ~ 1
tau   ~ 1
```

Site is a **random** intercept, so the published curves are those of the average site and
a new site can be placed on them.

Trained on participants with no diagnosis (per-model n in `manifest.json`, typically
~1000, age 0.5 to 66 years). A subject's standardised score is

```
z = sinh( tau · asinh( (y - mu) / (sigma · tau) ) - nu )    with z ~ N(0,1)
centile = Phi(z)
```

where `y = (raw value - centre) / scale`, the centre being the **median** of the
control values and the scale their standard deviation, using the constants in
`norm_params.csv`. The column is named `mean` there for backward compatibility.

## Repository layout

```
index.html                       paper page
charts.html                      interactive charts, self-contained
static/data/normative/
  <marker>.json                  mu and sigma over 200 ages × 2 sexes, nu, tau,
                                 per-site offsets (BLUPs of the random intercept)
  manifest.json                  catalogue and per-model fit diagnostics
  norm_params.csv                standardisation constants
  profile_bundle.json            all markers on a 120-point log age grid,
                                 fetched only when a data file is loaded
static/data/stats/               Shapiro, SMSE, MSLL, skewness, kurtosis per model
deeg-app/tools/extract_json.py   fitted .rds models -> per-marker JSON
deeg-app/tools/build_manifest.py JSON present -> manifest.json
```

Fitted `.rds` model objects are **not** in this repository and must not be added: they
embed the training data (per-participant values, ages, sites and residuals). `.gitignore`
blocks them.

## Known limitations

- **Site effect.** Site is a random intercept estimated on 14 training sites, with a
  between-site standard deviation that depends on the measure (median **0.22 SD**, from 0.00 to 1.07 for the whole-brain measures). The published curves are those of
  the average site. A new site's own offset is not known, and that uncertainty remains on
  any new subject's centile until it is estimated from local controls.
- **Convergence.** A model that does not meet the GAMLSS convergence criterion is flagged
  under the chart.
- **Age coverage.** Below about 2 years the models rest on a handful of participants, so
  the curves are poorly determined there, and the paper's confidence interval on the
  median widens sharply.
- **Regional models.** Only whole-brain measures are published while the regional models
  are refitted to this specification.

## Related repositories

- [PPSPrep](https://github.com/ppsp-team/PPSPrep) — preprocessing
- [Markers](https://github.com/Dub21/Markers) — feature extraction
- [PyNM](https://github.com/ppsp-team/PyNM) — normative modelling

## Acknowledgments
Parts of this project page were adopted from the [Nerfies](https://nerfies.github.io/) page.

## Website License
<a rel="license" href="http://creativecommons.org/licenses/by-sa/4.0/"><img alt="Creative Commons License" style="border-width:0" src="https://i.creativecommons.org/l/by-sa/4.0/88x31.png" /></a><br />This work is licensed under a <a rel="license" href="http://creativecommons.org/licenses/by-sa/4.0/">Creative Commons Attribution-ShareAlike 4.0 International License</a>.
