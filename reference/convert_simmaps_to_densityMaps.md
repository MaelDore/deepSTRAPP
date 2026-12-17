# Convert simmaps into densityMaps suitable for deepSTRAPP

Convert `simmaps` representing independent simulations of evolutionary
history into a `densityMaps` object suitable to use as input for a
deepSTRAPP run.

`simmaps` are mapping discrete character/geographic evolutionary history
as transitions in character states/geographic ranges across nodes and
branches of a phylogeny.

`densityMaps` are recording the posterior probability/frequencies of
being in a given state/range along branches. In deepSTRAPP format,
`densityMaps` is a list of objects of class `"densityMap"` where each
object corresponds to the frequency of presence/absence of a
state/range.

## Usage

``` r
convert_simmaps_to_densityMaps(
  simmaps,
  colors_per_levels = NULL,
  tol = 1e-05,
  verbose = TRUE
)
```

## Arguments

- simmaps:

  List of objects of class `"simmap"`, typically generated with
  [`prepare_trait_data()`](https://maeldore.github.io/deepSTRAPP/reference/prepare_trait_data.md)
  or
  [`phytools::make.simmap()`](https://rdrr.io/pkg/phytools/man/make.simmap.html),
  that represent discrete character/geographic evolutionary history
  (i.e., transitions in character states/geographic ranges) mapped along
  branches.

- colors_per_levels:

  Named character string. To set the colors to use to map each
  state/range posterior probabilities. Names = states/ranges; values =
  colors. If `NULL` (default), the
  [`rainbow()`](https://rdrr.io/r/grDevices/palettes.html) color scale
  will be used.

- tol:

  Positive numeric. To set the tolerance used to match node ages and
  time steps (i.e., consider them equal). Default = 1e-5.

- verbose:

  Logical. Whether to display progress every 100 edges. Default =
  `TRUE`.

## Value

The function returns a `densityMaps` as a list of objects of class
`"densityMap"`, where each object is mapping the frequency of
presence/absence of a state/range.

The number of objects depends on the number of states/ranges observed
across the `simmaps` provided for conversion. Each `densityMap` is named
as "Density_map_X" with X being each of the state/range recorded across
the `simmaps`.

Each `densityMap` is a list of three elements:

- `$tree` List of classes `"simmap"` and `"phylo"` that contains the
  phylogeny in [ape](https://rdrr.io/pkg/ape/man/ape-package.html)
  format and the mapping of states/ranges frequencies along branches in
  `$tree$maps`.

- `$cols` Named character strings. Colors mapped to the 0 to 1000 scale
  used to record frequencies in `$tree$maps`.

- `$states` Character string with two values. First entry is the absence
  of the state/range recorded as "Not X". Second entry is the presence
  of the state/range recorded as "X", X being the state/range name.

## Details

The function is a wrapper of the original
[`phytools::densityMap()`](https://rdrr.io/pkg/phytools/man/densityMap.html)
by Liam Revell. However, it does not produce a single `densityMap` for
binary states, but rather can handle `simmaps` mapping any number of
states/ranges, and produce a `densityMaps` list that summarizes the
frequency of presence/absence of each state/range in subsequent
`densityMap` objects.

Both `simmaps` and `densityMaps` objects can be used as inputs for a
deepSTRAPP run with
[`run_deepSTRAPP_for_focal_time()`](https://maeldore.github.io/deepSTRAPP/reference/run_deepSTRAPP_for_focal_time.md)
or
[`run_deepSTRAPP_over_time()`](https://maeldore.github.io/deepSTRAPP/reference/run_deepSTRAPP_over_time.md).

`simmaps` retain the identity of each simulated history, allowing
deepSTRAPP to keep track of which simulation generated each set of trait
values (i.e., states/ranges). However, retaining all simulated histories
can require substantial RAM, particularly for large phylogenies or many
simulations.

Alternatively, `densityMaps` summarize the frequency of states/ranges
across simulations. They require substantially less RAM and can be used
to visualize the overall uncertainty in trait evolution with
[`plot_densityMaps_overlay()`](https://maeldore.github.io/deepSTRAPP/reference/plot_densityMaps_overlay.md).

The trade-off is that `densityMaps` discard the identity of individual
simulations and therefore cannot be used to track which simulated
history generated a given set of trait values.

## See also

[`phytools::densityMap()`](https://rdrr.io/pkg/phytools/man/densityMap.html)
[`plot_densityMaps_overlay()`](https://maeldore.github.io/deepSTRAPP/reference/plot_densityMaps_overlay.md)
[`prepare_trait_data()`](https://maeldore.github.io/deepSTRAPP/reference/prepare_trait_data.md)

## Author

Maël Doré

## Examples

``` r
## Load data

# Load trait df
data(Ponerinae_trait_tip_data, package = "deepSTRAPP")
# Load phylogeny
data(Ponerinae_tree_old_calib, package = "deepSTRAPP")

# Extract categorical data with 3-levels
Ponerinae_cat_3lvl_tip_data <- setNames(object = Ponerinae_trait_tip_data$fake_cat_3lvl_tip_data,
                                         nm = Ponerinae_trait_tip_data$Taxa)
table(Ponerinae_cat_3lvl_tip_data)
#> Ponerinae_cat_3lvl_tip_data
#>     arboreal subterranean  terricolous 
#>          193          953          388 

# Select color scheme for states
colors_per_states <- c("forestgreen", "sienna", "goldenrod")
names(colors_per_states) <- c("arboreal", "subterranean", "terricolous")

 # (May take several minutes to run)
## Produce densityMaps using stochastic character mapping based on an ER Mk model
Ponerinae_cat_3lvl_data_old_calib <- prepare_trait_data(
    tip_data = Ponerinae_cat_3lvl_tip_data,
    phylo = Ponerinae_tree_old_calib,
    trait_data_type = "categorical",
    colors_per_levels = colors_per_states,
    evolutionary_models = "ER", # Use ER model
    run_stochastic_maps = TRUE,
    nb_simulations = 100, # Reduce number of simulations to save time
    seed = 1234, # Set seed for reproducibility
    return_simmaps = TRUE, # Return simmaps in the output
    plot_map = FALSE)
#> Warning: Entries in 'tip_data' were reordered to match 'phylo$tip.label.
#> 
#> 2026-12-17 11:51:04.753419 - Fit 1 evolutionary model(s): ER.
#> 
#> ------ ER model ------ 
#> 
#> GEIGER-fitted comparative model of discrete data
#>  fitted Q matrix:
#>                       arboreal  subterranean   terricolous
#>     arboreal     -0.0002508455  0.0001254227  0.0001254227
#>     subterranean  0.0001254227 -0.0002508455  0.0001254227
#>     terricolous   0.0001254227  0.0001254227 -0.0002508455
#> 
#>  model summary:
#>  log-likelihood = -45.665085
#>  AIC = 93.330171
#>  AICc = 93.332782
#>  free parameters = 1
#> 
#> Convergence diagnostics:
#>  optimization iterations = 100
#>  failed iterations = 0
#>  number of iterations with same best fit = 100
#>  frequency of best fit = 1.000
#> 
#>  object summary:
#>  'lik' -- likelihood function
#>  'bnd' -- bounds for likelihood search
#>  'res' -- optimization iteration summary
#>  'opt' -- maximum likelihood parameter estimates
#> 
#> 2026-12-17 11:51:08.281362 - Compare model fits.
#> 
#>    model      logL k      AIC     AICc delta_AICc Akaike_weights rank
#> ER    ER -45.66509 1 93.33017 93.33278          0            100    1
#> 2026-12-17 11:51:08.282212 - Run simulations for stochastic mapping.
#> 
#> make.simmap is sampling character histories conditioned on
#> the transition matrix
#> 
#> Q =
#>                   arboreal  subterranean   terricolous
#> arboreal     -0.0002508455  0.0001254227  0.0001254227
#> subterranean  0.0001254227 -0.0002508455  0.0001254227
#> terricolous   0.0001254227  0.0001254227 -0.0002508455
#> (specified by the user);
#> and (mean) root node prior probabilities
#> pi =
#>     arboreal subterranean  terricolous 
#>    0.3333333    0.3333333    0.3333333 
#> Done.
#> 2026-12-17 11:52:35.536543 - Extract ACE as posterior sampling from stochastic mapping.
#> 2026-12-17 11:52:38.164488 - Create densityMaps by summarizing simulations of evolutionary history (simmaps).
#> 
#> 2026-12-17 11:52:41.373203 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:52:42.028936 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:52:42.832166 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:52:44.339321 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:52:44.899486 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:52:45.143311 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:52:45.442471 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:52:45.693992 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:52:45.978615 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:52:46.274621 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:52:46.571587 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:52:47.084242 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:52:47.58238 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:52:48.362002 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:52:48.873061 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:52:49.746563 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:52:50.580264 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:52:51.196091 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:52:51.691263 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:52:52.12539 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:52:52.672205 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:52:53.312783 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:52:54.104391 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:52:54.648059 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:52:55.157413 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:52:55.780687 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:52:56.649342 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:52:58.001997 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:52:59.588496 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:53:00.961173 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:53:01.823276 - Posterior probabilities computed for State = arboreal - n°1/3
#> 2026-12-17 11:53:04.435872 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:53:05.128264 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:53:06.584811 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:53:07.840004 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:53:08.328568 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:53:08.544144 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:53:08.809949 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:53:09.038238 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:53:09.297283 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:53:09.568311 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:53:09.82101 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:53:10.2663 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:53:10.750843 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:53:11.476321 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:53:11.955267 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:53:12.733264 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:53:13.486892 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:53:14.043846 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:53:14.496711 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:53:14.876139 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:53:15.368066 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:53:15.947696 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:53:16.663953 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:53:17.147623 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:53:17.629336 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:53:18.196044 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:53:18.985425 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:53:20.205715 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:53:21.68521 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:53:22.930655 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:53:23.71732 - Posterior probabilities computed for State = subterranean - n°2/3
#> 2026-12-17 11:53:26.197587 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:53:26.856857 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:53:27.786438 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:53:29.237019 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:53:29.814832 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:53:30.060782 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:53:30.356725 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:53:30.631655 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:53:30.936434 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:53:31.906472 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:53:32.160908 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:53:32.609894 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:53:33.052281 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:53:33.73444 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:53:34.183355 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:53:34.956929 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:53:35.690379 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:53:36.252694 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:53:36.712285 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:53:37.086841 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:53:37.585036 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:53:38.176771 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:53:38.890527 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:53:39.394492 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:53:39.867987 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:53:40.425412 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:53:41.222044 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:53:42.452646 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:53:43.95416 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:53:45.220639 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:53:46.012151 - Posterior probabilities computed for State = terricolous - n°3/3

# Note that densityMaps are already produced by the [deepSTRAPP::prepare_trait_data()] function,
# but for the sake of example, we can convert the simmaps stored in the output into densityMaps,
# using [deepSTRAPP::convert_simmaps_to_densityMaps()].

## Convert simmaps to densityMaps as input format for deepSTRAPP
Ponerinae_densityMaps <- convert_simmaps_to_densityMaps(
   simmaps = Ponerinae_cat_3lvl_data_old_calib$simmaps)
#> 2026-12-17 11:53:48.739231 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:53:49.417953 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:53:50.236248 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:53:51.699253 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:53:52.271509 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:53:52.525529 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:53:52.83437 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:53:53.096757 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:53:53.390019 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:53:53.704142 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:53:54.008988 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:53:54.525445 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:53:55.046035 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:53:55.84343 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:53:57.133976 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:53:57.921547 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:53:58.674796 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:53:59.222033 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:53:59.668273 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:54:00.042753 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:54:00.548168 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:54:01.122111 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:54:01.859595 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:54:02.364985 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:54:02.846156 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:54:03.432714 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:54:04.242262 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:54:05.506713 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:54:06.954762 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:54:08.22085 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:54:08.992592 - Posterior probabilities computed for State = arboreal - n°1/3
#> 2026-12-17 11:54:11.607748 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:54:12.273055 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:54:13.07255 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:54:14.625569 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:54:15.194569 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:54:15.444315 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:54:15.757989 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:54:16.019825 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:54:16.317841 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:54:16.624115 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:54:16.924368 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:54:17.443449 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:54:17.957944 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:54:18.738458 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:54:19.257841 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:54:20.149627 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:54:21.002812 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:54:22.321065 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:54:22.767398 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:54:23.14303 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:54:23.635667 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:54:24.216789 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:54:24.907358 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:54:25.417009 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:54:25.876374 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:54:26.458729 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:54:27.264589 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:54:28.535764 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:54:30.011595 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:54:31.283054 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:54:32.090605 - Posterior probabilities computed for State = subterranean - n°2/3
#> 2026-12-17 11:54:34.784288 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:54:35.459729 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:54:36.26732 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:54:37.729583 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:54:38.300404 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:54:38.555739 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:54:38.867597 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:54:39.127537 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:54:39.425608 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:54:39.729121 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:54:40.031407 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:54:40.558198 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:54:41.076292 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:54:41.874435 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:54:43.127135 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:54:43.917295 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:54:44.678545 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:54:45.234673 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:54:45.679374 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:54:46.062398 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:54:46.560216 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:54:47.133785 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:54:47.859236 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:54:48.350779 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:54:48.825233 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:54:49.399497 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:54:50.202328 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:54:51.46236 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:54:52.903404 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:54:54.157692 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:54:54.940868 - Posterior probabilities computed for State = terricolous - n°3/3

# Plot densityMaps one by one
plot(Ponerinae_densityMaps[[1]]) # densityMap for state n°1 ("arboreal")

plot(Ponerinae_densityMaps[[2]]) # densityMap for state n°1 ("subterranean")

plot(Ponerinae_densityMaps[[3]]) # densityMap for state n°1 ("terricolous")


# Plot overlay of all densityMaps
plot_densityMaps_overlay(densityMaps = Ponerinae_densityMaps)


```
