# probGLS

The package probabilistic algorithm for geolocation data (probGLS) provides some simple algorithms to determine animal movements with uncertainty based on light-level geolocators.


## Installing

`probGLS` can be installed from GitHub, using the devtools package. 

```R
devtools::install_github("benjamin-merkel/probGLS")
```

If you don't have `devtools` installed already, install it first. 

```R
install.packages("devtools")
```

(probGLS otherwise does not need devtools for normal use.)

`probGLS` no longer needs `GeoLight`, `SGAT`, `sp` or `raster`.

Twilight events have to be calculated from the light data before `probGLS` is used, with a function of another package (e.g. `TwGeos`). Any data frame with the columns `tFirst`, `tSecond` and `type` can be used.



## UPDATE Dec 2026 (versions 0.9.8 to 0.9.10)

- removed the last dependencies on `sp` and `raster`: distances are now calculated inside `probGLS` (replaces `sp::spDists` and `sf::st_distance`) and so are the solar calculations formerly taken from `SGAT` (`thresholdEstimate`, `twilight`), which itself depends on `sp` and `raster`
- removed the dependency on `GeoLight`: the twilight outlier filter (`loess.quartile`) is now part of `probGLS`
- `prob_algorithm` is about 3 to 14 times faster and gives the same results as before when the same random seed is used
- `prob_algorithm` is split into five steps (`R/prob_algorithm_steps.R`)
- `load_NOAA_OISST_V2` reads all particles in a cloud in one block instead of one by one
- added option to load NOAA data directly online (this slows down the process though as each file needs 2.5 sec. The offline version is much faster)
- all plots are redrawn with `ggplot2`
- the land mask is now used when locations are chosen: with the default settings the animal can no longer be located in the Mediterranean, Black, Baltic and Caspian Sea (set `med.sea`, `black.sea`, `baltic.sea` or `caspian.sea` to `FALSE` for animals that use them), and `land.mask = FALSE` restricts locations to land
- offline version of the algorithm is now up to 14x faster than version 0.9.7
- most of these updates were done using Claude Fable 5.2


## UPDATE Dec 2022 (version 0.9.7)

This package received a major update Dec 2022.

- removed dependency on `raster` and `sp` (excluding `spDists` used when distance method chosen is "ellipsoid" bc it is faster than `st_distance`) and move to `sf`
- fixed a bug in `load_NOAA_OISST_V2` and streamlined the function
- updated plotting functions to adhere with the updated `prob_algorithm` output
- updated manuals for each function