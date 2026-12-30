# Meteors in DESI

[![License: MITNC-1.1](https://img.shields.io/badge/License-MITNC--1.1-red.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25800165.svg)](https://doi.org/10.5281/zenodo.25800165)

**186 meteors found in the public spectra of the Dark Energy Spectroscopic Instrument (DESI), Data Release 1, with a tool to check each one yourself.**

DESI measures the spectra of about 5,000 stars and galaxies at a time through optical fibers. Now and then a meteor crosses the field during an exposure and leaves its light in the few fibers under its path. Those fibers then show lines of magnesium and calcium, from the meteoroid, and of oxygen and nitrogen, from the air around it.

![Exposure 93478](figures/record_meteor_93478.png)
*The meteor that lit the most fibers: 12 June 2021, exposure 93478. Top: its spectrum. Bottom: the fibers with meteor lines form one line across the field. All 16 fibers on the track show it, and none of the 1,842 fibers away from it do.*

## Check one yourself

```
pip install -r requirements.txt
python check_meteor.py 93478              # downloads about 100 MB per petal from DESI's public server
python check_meteor.py 93478 --shift 9    # same search 9 Å off the true wavelengths: finds nothing
```

It starts from DESI's calibrated spectra, looks for the lines in every fiber, searches for a track from scratch, and draws a figure like the one above. Any `expid` in [`data/meteors.csv`](data/meteors.csv) works.

## How they were found

In every fiber we measure 13 lines. A candidate is three or more fibers, each with at least two lines above 4σ, within 5 arcsec of one great circle in one exposure or tile. Each candidate is then judged on single exposures, using all fibers of the petals (tenths of the field) it crosses. It is accepted if the chance that its fibers line up by accident is below 1%.

| | Exposures searched | Candidates | Accepted |
|---|---|---|---|
| Main survey, dark and bright programs | 5,989 | 253 | 142 |
| Survey validation | 2,602 | 65 | 44 |

**Why we believe them**

- Repeating the search 9 Å above and below the true wavelengths gave no tracks at all: none in 5,204 trials on the validation exposures and none in 594 on the main survey.
- For 26 of the meteors, DESI took other exposures of the same field. In 25 the track is gone; in one, a single fiber on it still shows three lines.
- The accidental-alignment limits of all 186 add up to 0.34, so we expect less than one false track of that kind.

**What to be careful about**

- 35 of the 186 rest on only three fibers. They are the least certain.
- The search misses many. In tests with artificial meteors added to real exposures, about 40% of narrow trails are missed even when bright, because they cross too few fibers. The number found is not a rate.
- DESI does not record when during the exposure (typically 17 minutes) a meteor passed, nor its speed, height or distance.

## A pattern: wider trails have weaker magnesium

Many trails are wider than the blur expected of a telescope focused at infinity. Where the width could be fitted (107 of 186), the wider trails show weaker magnesium relative to oxygen and nitrogen.

![Line ratio against width](figures/fig3_ratio_width.png)

This was noticed in a first set of 67 meteors. The method and the criterion were then fixed, and the relation was tested once on 40 new meteors. It held: Spearman −0.54 (95% range about −0.72 to −0.27, one-sided p ≈ 0.0003). Artificial meteors with no such relation, passed through the same steps, show none. `python width_ratio.py` repeats the test from the table.

A natural explanation is speed and height. Faster meteors are known to have stronger air lines and to glow higher up, where trails are wider. **DESI cannot confirm this**, because it measures neither. A comparison with known meteor showers was inconclusive.

Other details came to light only after looking at the data, so treat them as ideas to test, not results. In wide trails the magnesium light seems more concentrated toward the center than the air light, and oxygen is weaker relative to nitrogen.

## What is and is not new

Meteors in large spectroscopic surveys are not a new discovery. The HETDEX survey reports 96 of them and masks them as contamination ([Mentuch Cooper et al. 2026](https://arxiv.org/abs/2606.04208)). Single meteors have been caught by chance with large telescopes, including [the VLT in 2002](https://www.eso.org/public/news/eso0424/). That trails widen with height and that air lines strengthen with speed were both known before.

We found no earlier list of meteors in DESI, and no earlier measurement of the relation between trail width and magnesium. Our literature search was not exhaustive. If you know of one, please open an issue.

## Files

| | |
|---|---|
| `data/meteors.csv` | One row per meteor |
| `data/fibers.csv` | Line fluxes and S/N of all 6,004 fibers within 36 arcsec of the tracks |
| `data/rejected_tracks.csv` | The 132 candidates that were not accepted |
| `data/README.md` | What every column means |
| `check_meteor.py` | Check a meteor against DESI's public files |
| `desi_meteors.py` | The detection method |
| `width_ratio.py` | Repeats the width test |

## How to cite

> Adkisson, M. (2026). *186 meteors in the public spectra of the Dark Energy Spectroscopic Instrument (DESI DR1)*. Zenodo. https://doi.org/10.5281/zenodo.25800165

This DOI always leads to the newest version. Version 1.0 is [10.5281/zenodo.25800166](https://doi.org/10.5281/zenodo.25800166).

## Status

This is an independent analysis of public data. It has not been peer reviewed, and it is not a product of the DESI collaboration. Corrections are welcome.

## License and credit

The code, tables, figures and text here are under the [MIT + No Capture License, MITNC-1.1](LICENSE). It gives everyone the freedoms of the MIT license, including commercial use, except AI companies that train on public work and then either restrict what research their public models will help with while keeping an unrestricted one, or reserve their best models for selected partners. You may use AI tools on this material for your own purposes. This is a source-available license, not an open-source one by the OSI definition.

The DESI spectra themselves are not covered by it. They are public under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for anyone. The tables here are measurements made from them.

Please also cite the data release: DESI Collaboration et al. 2026, *Data Release 1 of the Dark Energy Spectroscopic Instrument*, AJ 171, 285 ([arXiv:2503.14745](https://arxiv.org/abs/2503.14745)).

> This research used data obtained with the Dark Energy Spectroscopic Instrument (DESI). DESI construction and operations is managed by the Lawrence Berkeley National Laboratory. This material is based upon work supported by the U.S. Department of Energy, Office of Science, Office of High-Energy Physics, under Contract No. DE–AC02–05CH11231, and by the National Energy Research Scientific Computing Center, a DOE Office of Science User Facility under the same contract. Additional support for DESI was provided by the U.S. National Science Foundation (NSF), Division of Astronomical Sciences under Contract No. AST-0950945 to the NSF’s National Optical-Infrared Astronomy Research Laboratory; the Science and Technology Facilities Council of the United Kingdom; the Gordon and Betty Moore Foundation; the Heising-Simons Foundation; the French Alternative Energies and Atomic Energy Commission (CEA); the National Council of Humanities, Science and Technology of Mexico (CONAHCYT); the Ministry of Science and Innovation of Spain (MICINN), and by the DESI Member Institutions: www.desi.lbl.gov/collaborating-institutions. The DESI collaboration is honored to be permitted to conduct scientific research on I’oligam Du’ag (Kitt Peak), a mountain with particular significance to the Tohono O’odham Nation. Any opinions, findings, and conclusions or recommendations expressed in this material are those of the author(s) and do not necessarily reflect the views of the U.S. National Science Foundation, the U.S. Department of Energy, or any of the listed funding agencies.
