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
#> 2026-12-17 11:01:03.051186 - Fit 1 evolutionary model(s): ER.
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
#> 2026-12-17 11:01:06.464135 - Compare model fits.
#> 
#>    model      logL k      AIC     AICc delta_AICc Akaike_weights rank
#> ER    ER -45.66509 1 93.33017 93.33278          0            100    1
#> 2026-12-17 11:01:06.465568 - Run simulations for stochastic mapping.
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
#> 2026-12-17 11:02:48.05162 - Extract ACE as posterior sampling from stochastic mapping.
#> 2026-12-17 11:02:50.667252 - Create densityMaps by summarizing simulations of evolutionary history (simmaps).
#> 
#> 2026-12-17 11:02:54.169352 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:02:55.439395 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:02:56.278446 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:02:57.832738 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:02:58.428343 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:02:58.672397 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:02:58.975 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:02:59.232518 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:02:59.5242 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:02:59.829266 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:03:00.136439 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:03:00.686625 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:03:01.222112 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:03:02.048735 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:03:02.595955 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:03:03.538475 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:03:04.438857 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:03:05.097978 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:03:05.632519 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:03:06.072608 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:03:06.682655 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:03:07.365535 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:03:08.205153 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:03:08.795272 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:03:09.351648 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:03:10.034611 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:03:11.044632 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:03:12.567158 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:03:14.305338 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:03:15.830523 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:03:16.773253 - Posterior probabilities computed for State = arboreal - n°1/3
#> 2026-12-17 11:03:19.44842 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:03:20.182439 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:03:21.206419 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:03:22.852296 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:03:23.483248 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:03:23.777402 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:03:24.108683 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:03:24.377749 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:03:24.687054 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:03:25.657071 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:03:25.947921 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:03:26.479388 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:03:27.01113 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:03:27.830487 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:03:28.363431 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:03:29.298513 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:03:30.193338 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:03:30.839327 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:03:31.350069 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:03:31.783157 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:03:32.35125 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:03:33.021959 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:03:33.849269 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:03:34.429332 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:03:34.962956 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:03:35.633147 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:03:36.568116 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:03:38.101976 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:03:39.808908 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:03:41.29953 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:03:42.22137 - Posterior probabilities computed for State = subterranean - n°2/3
#> 2026-12-17 11:03:45.048999 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:03:45.847466 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:03:46.757173 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:03:48.429623 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:03:49.070837 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:03:49.333631 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:03:49.66953 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:03:50.583961 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:03:50.873349 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:03:51.179355 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:03:51.467444 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:03:51.992159 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:03:52.506953 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:03:53.326331 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:03:53.852199 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:03:54.781343 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:03:55.671705 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:03:56.306081 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:03:56.819066 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:03:57.242415 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:03:57.816375 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:03:58.4735 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:03:59.328168 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:03:59.896508 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:04:00.446209 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:04:01.10627 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:04:02.086185 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:04:03.571587 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:04:05.27582 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:04:06.765476 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:04:07.667481 - Posterior probabilities computed for State = terricolous - n°3/3

# Note that densityMaps are already produced by the [deepSTRAPP::prepare_trait_data()] function,
# but for the sake of example, we can convert the simmaps stored in the output into densityMaps,
# using [deepSTRAPP::convert_simmaps_to_densityMaps()].

## Convert simmaps to densityMaps as input format for deepSTRAPP
Ponerinae_densityMaps <- convert_simmaps_to_densityMaps(
   simmaps = Ponerinae_cat_3lvl_data_old_calib$simmaps)
#> 2026-12-17 11:04:10.611593 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:04:11.360214 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:04:12.270893 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:04:13.947186 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:04:14.590442 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:04:14.849777 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:04:15.173716 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:04:15.455965 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:04:15.778563 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:04:16.1092 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:04:16.462165 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:04:17.043664 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:04:17.611207 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:04:18.500948 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:04:19.721751 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:04:20.644415 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:04:21.522726 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:04:22.153294 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:04:22.662402 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:04:23.077872 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:04:23.646106 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:04:24.305126 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:04:25.117945 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:04:25.684084 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:04:26.215568 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:04:26.874464 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:04:27.800797 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:04:29.280048 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:04:30.972306 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:04:32.441031 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:04:33.343934 - Posterior probabilities computed for State = arboreal - n°1/3
#> 2026-12-17 11:04:36.023798 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:04:36.776021 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:04:37.689621 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:04:39.496367 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:04:40.132783 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:04:40.389276 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:04:40.718591 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:04:40.997366 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:04:41.30773 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:04:41.638058 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:04:41.956731 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:04:42.53107 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:04:43.10218 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:04:43.98857 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:04:44.564925 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:04:45.583111 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:04:46.548297 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:04:47.867316 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:04:48.372724 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:04:48.803458 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:04:49.365949 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:04:50.033662 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:04:50.855884 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:04:51.466634 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:04:51.995178 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:04:52.656794 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:04:53.626656 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:04:55.102345 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:04:56.802326 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:04:58.292977 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:04:59.240424 - Posterior probabilities computed for State = subterranean - n°2/3
#> 2026-12-17 11:05:02.058307 - Posterior probability computed for edge n°100/3066
#> 2026-12-17 11:05:02.805425 - Posterior probability computed for edge n°200/3066
#> 2026-12-17 11:05:03.71551 - Posterior probability computed for edge n°300/3066
#> 2026-12-17 11:05:05.382771 - Posterior probability computed for edge n°400/3066
#> 2026-12-17 11:05:06.018326 - Posterior probability computed for edge n°500/3066
#> 2026-12-17 11:05:06.279262 - Posterior probability computed for edge n°600/3066
#> 2026-12-17 11:05:06.616549 - Posterior probability computed for edge n°700/3066
#> 2026-12-17 11:05:06.888124 - Posterior probability computed for edge n°800/3066
#> 2026-12-17 11:05:07.20471 - Posterior probability computed for edge n°900/3066
#> 2026-12-17 11:05:07.530337 - Posterior probability computed for edge n°1000/3066
#> 2026-12-17 11:05:07.851882 - Posterior probability computed for edge n°1100/3066
#> 2026-12-17 11:05:08.428544 - Posterior probability computed for edge n°1200/3066
#> 2026-12-17 11:05:08.991796 - Posterior probability computed for edge n°1300/3066
#> 2026-12-17 11:05:09.883092 - Posterior probability computed for edge n°1400/3066
#> 2026-12-17 11:05:10.462578 - Posterior probability computed for edge n°1500/3066
#> 2026-12-17 11:05:11.476627 - Posterior probability computed for edge n°1600/3066
#> 2026-12-17 11:05:12.4335 - Posterior probability computed for edge n°1700/3066
#> 2026-12-17 11:05:13.13423 - Posterior probability computed for edge n°1800/3066
#> 2026-12-17 11:05:13.687401 - Posterior probability computed for edge n°1900/3066
#> 2026-12-17 11:05:14.161977 - Posterior probability computed for edge n°2000/3066
#> 2026-12-17 11:05:15.446285 - Posterior probability computed for edge n°2100/3066
#> 2026-12-17 11:05:16.093871 - Posterior probability computed for edge n°2200/3066
#> 2026-12-17 11:05:16.918374 - Posterior probability computed for edge n°2300/3066
#> 2026-12-17 11:05:17.475839 - Posterior probability computed for edge n°2400/3066
#> 2026-12-17 11:05:18.010732 - Posterior probability computed for edge n°2500/3066
#> 2026-12-17 11:05:18.663229 - Posterior probability computed for edge n°2600/3066
#> 2026-12-17 11:05:19.588201 - Posterior probability computed for edge n°2700/3066
#> 2026-12-17 11:05:21.052481 - Posterior probability computed for edge n°2800/3066
#> 2026-12-17 11:05:22.744902 - Posterior probability computed for edge n°2900/3066
#> 2026-12-17 11:05:24.210036 - Posterior probability computed for edge n°3000/3066
#> 2026-12-17 11:05:25.16133 - Posterior probabilities computed for State = terricolous - n°3/3

# Plot densityMaps one by one
plot(Ponerinae_densityMaps[[1]]) # densityMap for state n°1 ("arboreal")

plot(Ponerinae_densityMaps[[2]]) # densityMap for state n°1 ("subterranean")

plot(Ponerinae_densityMaps[[3]]) # densityMap for state n°1 ("terricolous")


# Plot overlay of all densityMaps
plot_densityMaps_overlay(densityMaps = Ponerinae_densityMaps)


```
