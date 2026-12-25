# Published data, digitized for calibration and validation

Values read on the figures and tables of open access articles: two on the bioleaching of
sulfide residues in stirred reactors, one on the precipitation of gypsum from solution.

| Source | System | Points extracted | Licence of the article |
|---|---|---|---|
| `hubau2020/` | Secondary ore of Sotkamo, 3 consortia (42, 48, 55 °C), 2 L batch reactors, and 3 abiotic tests at 55 °C | 616 points from figures, 2 tables | CC BY-NC-ND 4.0 |
| `makinen2020/` | Tailings rich in cobalt-bearing pyrite (Co 1.17 %), flasks, 1 L batch reactors, 10 L mini-pilot run continuously then in batch | 246 points from figures, 3 tables, values quoted in the text | CC BY 4.0 |
| `ossorio2017/` | Gypsum precipitated from equimolar mixtures of CaCl2 and Na2SO4, 50 to 150 mmol/L, 4 to 40 °C, stirred, followed by diffraction | 249 points from one figure (8 curves of crystallisation); 23 induction times and fitted constants from 4 supplementary tables | CC BY 4.0 |

## Licence and status of these values

**These values are not covered by the licence of the package**, neither the
`AGPL-3.0-only` licence nor a commercial licence (see
[`COMMERCIAL.md`](../../COMMERCIAL.md)). They are numerical values read on published
figures and tables; each directory holds a `NOTICE` file with the source, its DOI and
the licence of the article. Cite the article at each reuse. The figures of the articles
are not reproduced in this repository. The values of a directory are withdrawn on request
of a rights holder: open an issue or write to the address given in `COMMERCIAL.md`.

## Layout

```
<source>/
├── NOTICE            source, DOI, licence of the article, status of the values
├── metadata.yaml     reference, operating conditions, measurement methods,
│                     digitization method, resolution, statuses, assumptions
├── mineralogy.yaml   mineralogy of the solid reconciled with its elemental analysis
│                     (bioleaching sources)
└── donnees/          one CSV file per figure or panel, one per table
```

The digitization scripts and their configurations are in
[`tools/digitization`](../../tools/digitization).

## Format of the CSV files of curves

| Column | Content |
|---|---|
| `serie` | Test and quantity (for example `Eh_N55_55C`, `Co_SL_100gL`) |
| `t_jour` | Time in days |
| `valeur` | Digitized value |
| `unite` | Unit (mV_SHE, mg/L, pct, pH, mol_H_per_kg, mmol_H) |
| `statut` | Reliability of the point (see `metadata.yaml`) |

**Left in French**: the name of the directory `donnees/`, the names of the files, the
names of the columns above and of the tables, the names of the series and the values of
`statut` (for example `superpose`, `attribution_incertaine`, `marqueur_pale`,
`lecture_visuelle`, `trait_sans_marqueur`, `texte`), which the configurations of the
examples read; and the comments and messages of the digitization scripts. The main
statuses are described in English in each `metadata.yaml`.

In `ossorio2017/` the table of the supplementary material keeps English column names
(`tables_S3_S6_pure_system.csv`), and its induction times are repeated in the format
above (`induction_times.csv`) so that the configurations can read them: an induction
time is a duration, its `t_jour` is not used and holds 0, and its value is in seconds.
Likewise the digitized curves keep English column names (`fig3_alpha.csv`) and are
repeated in the format above (`alpha_curves.csv`), where `t_jour` holds minutes from the
mixing, not days.

The statuses `attribution_incertaine` (uncertain attribution) and `superpose` (merged
markers) mostly concern the first days, when the curves cross. The value is reliable, the
series the point belongs to is not always.

## Method

1. Extraction of the images of the figures from the PDF of the article.
2. Calibration of the axes on the tick labels (linear regression, residual below one pixel).
3. Reading of each point on a gridded enlargement.
4. Automatic recentring on the centre of the nearest marker
   (`tools/digitization/digitize.py`, function `refine`).
5. Bars: automatic detection of the upper edge (`bar_top`), checked by eye.
6. Visual check of each figure, the points being drawn over it. These overlays reproduce
   the figures of the articles: they are not distributed.

To digitize a figure again:
`python tools/digitization/run_fig.py tools/digitization/configs/<config>.py`, with the
images extracted from the PDF of the article at the paths named in the configuration.
The images are not distributed either.

## Points of attention for modelling

- **Fe(II) and Fe(III) are measured separately in neither source**: only the total iron
  is. The redox potential is the only information on the Fe(III)/Fe(II) ratio.
- **Eh**: already converted to SHE by the authors in both articles.
- **Dates and volumes of the additions of acid and base**: not published. The totals
  (Mäkinen) and the curve of the sulfate brought by the regulation (Hubau, Fig. 6) allow
  to rebuild them.
- **Particle size**: only the d80 is known (235 µm for Hubau, below 13 µm for Mäkinen).

- **Gypsum (Ossorio)**: the measured quantity is a normalised fraction, not an amount;
  the zero of time is known to about 15 s; the induction times of three reflections of
  the same experiment differ by up to a factor of 4; the curves and the induction times
  come from the same measurements (see `ossorio2017/metadata.yaml`).

## Citation

Hubau A., Guezennec A.-G., Joulian C., Falagán C., Dew D., Hudson-Edwards K.A. (2020).
Bioleaching to reprocess sulfidic polymetallic primary mining residues: Determination of
metal leaching mechanisms. *Hydrometallurgy* 197, 105484.
https://doi.org/10.1016/j.hydromet.2020.105484

Mäkinen J., Salo M., Khoshkhoo M., Sundkvist J.-E., Kinnunen P. (2020). Bioleaching of
cobalt from sulfide mining tailings; a mini-pilot study. *Hydrometallurgy* 196, 105418.
https://doi.org/10.1016/j.hydromet.2020.105418

Ossorio M., Stawski T., Rodríguez-Blanco J., Sleutel M., García-Ruiz J., Benning L.,
Van Driessche A. (2017). Physicochemical and additive controls on the multistep
precipitation pathway of gypsum. *Minerals* 7(8), 140. https://doi.org/10.3390/min7080140
