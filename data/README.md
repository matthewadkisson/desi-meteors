# Columns

Wavelengths are in vacuum. Fluxes are in 10⁻¹⁷ erg s⁻¹ cm⁻², as calibrated by DESI for a source visible during the whole exposure; a meteor shines for about a second, so only ratios between lines mean anything directly.

## meteors.csv

| Column | Meaning |
|---|---|
| `expid`, `night` | DESI exposure number, and the night it belongs to (local date at sunset, YYYYMMDD) |
| `survey` | `main` or `sv` (survey validation) |
| `exposure_start_mjd`, `exposure_s` | Start (Modified Julian Date, UTC) and length of the exposure. The meteor passed at an unknown moment within it |
| `ra_deg`, `dec_deg` | Center of the fibers that defined the track, J2000 |
| `fibers_3lines_on_track` | Fibers within 6.4 arcsec of the track with three or more lines above 4σ |
| `fibers_on_track` | All usable fibers within 6.4 arcsec of the track |
| `fibers_3lines_off_track` | Fibers more than 43 arcsec from the track with three or more lines |
| `chance_bound` | Upper limit on the chance that such a track is an accidental alignment. `check_meteor.py` can give a larger value, because it searches fewer petals |
| `other_exposures_same_tile` | Other exposures of the same field that were checked |
| `fibers_3lines_in_other_exposures` | The most fibers with three or more lines on the same track in any of those |
| `metal_air_ratio` | Flux of Mg I 5174, 5185, 5530, 8809 divided by that of the seven O I and N I lines, summed over fibers with three or more lines |
| `radius1_arcsec`, `_lo`, `_hi` | Trail radius from the first fit, which the statistical test used: an out-of-focus disk of free size, on the track as found by the search. 45 is the limit of the fit |
| `width_sample` | `first`: the set in which the width relation was noticed. `new`: the set it was tested on |
| `radius2_arcsec`, `_lo`, `_hi` | Radius of a glowing column added to the telescope blur, fitted together with a corrected track. Made after the test, and the better estimate. 60 is the limit of the fit, and values above about 25 are rough |

Radii are missing where too few fibers were lit.

## fibers.csv

One row per fiber within 36 arcsec of a track. `kind` is `TGT` (aimed at a star or galaxy) or `SKY` (aimed at blank sky). `offset_arcsec` is the distance from the track and `along_arcsec` the position along it; both use the track found by the search, refitted to the fibers with three or more lines. In 19 of the 107 meteors with fitted radii, that track was later found to be off by more than 20 arcsec somewhere along it. `flux_…` and `sn_…` give the flux and signal-to-noise of each line; both are 0 where the line could not be measured. Absorption lines of the target star can make the magnesium and calcium values negative.

## rejected_tracks.csv

Candidates with a chance limit of 1% or more. Some are probably real meteors that crossed too few fibers.

## License

These tables are under the [MITNC-1.1 license](../LICENSE) (`LicenseRef-MITNC-1.1`). They were measured from DESI Data Release 1, which is CC BY 4.0; see the main README for the credit it asks for.
