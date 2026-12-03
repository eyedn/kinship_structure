# kinship_structure

The degree pipeline calculates pedigree steps and closest-relationship degree,
without kinship coefficients. Its defaults are 50 generations (G0–G49), seed 1,
and one constant-size population of N=1,000 under each of two dioecious
mating schemes. Every size/scheme combination independently starts with seed 1.

Both simulation and analysis check `nanoparquet`, `ggplot2`, `scales`, `magick`,
and `svglite` before processing data. Missing packages are installed from the
configured R repositories (CRAN defaults to `https://cloud.r-project.org`).
Available packages are reused without upgrading them.

`R_utils/ensure.degree.dependencies.R` implements this preflight. It installs
into `KINSHIP_DEGREE_R_LIBRARY` when set, otherwise the first `R_LIBS_USER`
directory, with an R-version-specific home-library fallback. The chosen library
is added to the session's search path. An installation lock serializes array
tasks; waiting tasks recheck packages after the installer finishes. The lock
wait limit is 30 minutes. Installation failure stops the task with the missing
package names and installation log; network access and system prerequisites
(such as ImageMagick development libraries for a source install) are required.

For a custom shared library, set the environment variable before launching R or
the submission wrapper:

```sh
KINSHIP_DEGREE_R_LIBRARY="$HOME/R/kinship_structure-library" \
  bash simulated_kinship_degrees.sh
```

### Submit simulation and analysis

Run the submission wrapper with `bash`, from any directory:

```sh
bash /path/to/kinship_structure/simulated_kinship_degrees.sh
bash simulated_kinship_degrees.sh --generations 4 \
  --population-sizes 10,20 --seed 1 --output-dir ~/scratch/kinship_structure
```

Named arguments retain the separate-value syntax above. `--population-sizes`
identifies independent runs, rather than a changing population trajectory.
Unknown, duplicate, missing and invalid arguments are rejected. The wrapper
creates a unique `degrees_<timestamp>_<suffix>/` batch directory and submits
exactly two jobs: a simulation array and one analysis job with an `afterok`
dependency on the complete array. The default array has two tasks: task 1 is
N=1,000 monogamous and task 2 is N=1,000 nonmonogamous.
For task index `i`, size is the `ceiling(i / 2)` entry; odd tasks are monogamous
and even tasks are nonmonogamous. A custom list produces twice as many tasks
as sizes. Both Slurm scripts request
partition `qcb`, account `jazlynmo_738`, one node, one task, one CPU, 64 GB
(`--mem=64G`), and 48 hours, and load `rstats/4.5.1`.

The wrapper prints the batch directory and both job IDs. Logs remain under
`/home1/karatas/logs/kinshipDegrees`, with `%A_%a` in simulation filenames to
separate array tasks. `KINSHIP_DEGREE_LOG_DIR` can override the log directory.
If analysis submission fails, the simulation remains submitted; the wrapper
prints the exact command to submit analysis with the original dependency.

### Numerical model and storage

The two metrics are minimum path recurrences:

- **Pedigree steps:** parent–child = 1, full or half siblings = 2, full or half
  first cousins = 4.
- **Closest-relationship degree:** parent–child and full siblings = 1, half
  siblings and grandparent–grandchild = 2, full first cousins = 3, half first
  cousins = 4. This minimum recurrence with a full-sibling override does not
  measure accumulated genetic relatedness or inbreeding.

Founders are unrelated, self-values are zero, and unrelated values are `Inf`.
Child-to-existing values are one plus the minimum parental value; distinct
child-to-child values are two plus the minimum of four parental values. The
relationship metric overrides full siblings to 1, including reversed parent
order. Shared descendants never shorten old pairs.

Every cohort receives a shuffled balanced vector of exactly N/2 females and
N/2 males, with sex fixed for life. New simulations require even N. Every child
has one mother (`parent.1`) and one father (`parent.2`) from the immediately
preceding cohort; related individuals may mate.

- **Monogamous:** randomly pair males and females into N/2 exclusive couples,
  then independently sample one couple with replacement for each offspring.
  Couples can have zero or multiple offspring. Exclusivity covers their single
  breeding generation.
- **Not strictly monogamous** (`nonmonogamous` in paths): independently sample
  a mother and a father with replacement for each offspring. Multiple mates
  are permitted but not required.

Only three cohorts remain active, and retained values survive cohort expiry. The helper restores the caller's RNG
state. Block size does not change parent sampling or numerical results.

The simulation retains cohort-aligned raw-byte tiles, one byte per unordered
pair per metric; byte 255 encodes Unrelated. Self-pairs are implicit. Finite
values 1–254 support up to 128 generations. The default block size is 512 and
maximum is 4,096. `advance.degree.state()` consumes its mutable tile environment;
an earlier state object is not an independent snapshot.

Each task exports directly from its final tiles, without recomputing distances
or building a full pair table. Each Snappy-compressed Parquet part contains at
most 1,000,000 rows, including when a single tile exceeds that limit. Distances
are stored as doubles, with numeric `Inf` for Unrelated. Counts use doubles to
remain exact above R's integer limit. Each combination uses its own lock and
staging storage and is renamed to
`N_<size>/<scheme>/` only after every export succeeds. Existing completed
combinations are never overwritten. Earlier batches remain intact.

Each completed `N_<size>/<scheme>/` contains only these Parquet tables:

| File | Columns / contents |
| --- | --- |
| `configuration.parquet` | One row: `format.version` (2), `scheme`, `expected.schemes`, `population.size`, comma-separated `expected.population.sizes` in array order, `generations`, `seed`, `block.size`, `fps`, `rng.kind`, `normal.kind`, `sample.kind` |
| `parents.parquet` | `id`, `generation`, `sex`, `parent.1` (mother), `parent.2` (father); all individuals, with missing founder parents |
| `generations.parquet` | `generation`, `label`, `cohort.sizes`, `active.size`, `pair.count`, `elapsed.seconds` |
| `steps_histograms.parquet` | `generation`, `label`, `degree`, `count`, `proportion` |
| `relationship_histograms.parquet` | Same columns, for closest-relationship degree |
| `newest_steps_histograms.parquet` | Same histogram columns, restricted to unordered distinct pairs within the newest cohort |
| `newest_relationship_histograms.parquet` | Same newest-cohort view for closest-relationship degree |
| `mating_pairs.parquet` | `generation` of offspring, `mother`, `father`, `offspring.count`; includes every monogamous couple, including zero offspring; nonmonogamous rows are observed pairs |
| `final_pairs/part-*.parquet` | `id.1`, `id.2`, `steps`, `relationship`; each unordered distinct final active pair exactly once, with `id.1 < id.2` |
| `package_versions.parquet` | `package`, `version`; R and loaded package versions |

IDs are unique within a combination and reused across independent populations.
Parents include expired individuals, while final pairs include only the final active
cohorts. Summary denominators include every unordered distinct active pair,
including Unrelated, and counts sum to `choose(N * min(g + 1, 3), 2)`
at generation g. Active cohorts are the newest and up to two preceding cohorts.
Newest-cohort denominators are `choose(N, 2)` at every generation. Histograms
retain
all integer categories through the run's largest observed finite value plus
`Inf`, including zero-count categories at every generation. A founders-only run
contains only Unrelated. No configuration R files, text sidecars, numerical RDS,
or CSV outputs are produced by the degree pipeline.

### Analysis-only reruns and OnDemand

Select a batch explicitly; analysis never guesses the latest batch:

```sh
Rscript analyze_simulated_kinship_degrees.R \
  --batch-dir ~/scratch/kinship_structure/degrees_<timestamp>_<suffix>
# On CARC, from the project checkout:
sbatch analyze_kinship_degrees.slurm.sh \
  --batch-dir ~/scratch/kinship_structure/degrees_<timestamp>_<suffix>
```

In USC OnDemand RStudio, open this project and run:

```r
DEFAULT.DEGREE.BATCH.DIR <- path.expand(
  "~/scratch/kinship_structure/degrees_<timestamp>_<suffix>")
source("analyze_simulated_kinship_degrees.R")
ANALYSIS.DIR
names(SUMMARIES)
print(PLOTS[["N_1000/monogamous"]]$steps_first10_faceted)
```

The analysis script has an uppercase editable batch-directory default at the
top and can be run line by line from the project checkout. Sourced execution
ignores unrelated command-line arguments. Loaded summary tables remain in
`SUMMARIES`, and the named ggplot collections remain in `PLOTS`.
`STATISTICS$events`, `STATISTICS$boxes`, and `COMPARISON.PLOTS` expose the new
comparison tables and six named plots interactively. All expected
sizes, table presence, consistent settings and summary denominators are checked
before rendering. Standard plots load only configuration and summary Parquet
tables, and do not load parents or final pairs or call simulation functions.

For live analysis, inspect the loaded tables and modify a plot in the RStudio
session:

```r
head(SUMMARIES[["N_1000/monogamous"]]$steps)
plot <- PLOTS[["N_1000/monogamous"]]$steps_first10_faceted +
  ggplot2::labs(title = "Pedigree steps")
print(plot)
```

To update all saved figures, edit `R_utils/plot.degree.histograms.R` or
`R_utils/plot.degree.comparisons.R` or `R_utils/theme.manuscript.R`, then source
`analyze_simulated_kinship_degrees.R` again with the same selected batch.
This reloads the helpers and saved summaries, creates a new analysis directory,
and regenerates PNGs, matching ggplot RDS files, and GIFs. Run the second R
script from the top when executing it line by line so the helpers, batch path,
and summaries are initialized. The simulation does not run again.

Every analysis creates a unique
`analysis_<timestamp>_<suffix>/N_<size>/<scheme>/` inside the selected batch. Earlier
analyses and simulation data are preserved. For each metric prefix `steps` and
`relationship`, analysis writes:

- `<prefix>_first10_faceted.png` and matching `.rds`: G0–G9, or all available
  early generations.
- `<prefix>_snapshots_faceted.png` and matching `.rds`: G0, G10, … and the final
  generation (G49 by default).
- `<prefix>_histogram.gif`: every generation in numeric order, 25 fps by default,
  looping continuously, without interpolation; GIFs have no RDS counterpart.

At the analysis directory root, six additional static plots each have PNG
and matching ggplot RDS files:

- `event_active` and `event_newest`: first generation with zero Unrelated pairs,
  shared by both metrics. Missing events have `NA` event times and explicit
  `censored = TRUE` in `event_statistics.parquet`. Hollow upward triangles
  labeled `>49` (or the custom last generation) show censoring; lines do not
  cross censored points. Both schemes use the same population-size coordinates;
  circular legend symbols identify their colors.
- `final_steps_active`, `final_steps_newest`, `final_relationship_active`, and
  `final_relationship_newest`: side-by-side scheme violins, each containing a
  narrow boxplot. Violins use count-weighted Gaussian densities with a bandwidth
  of 0.5 degree and equal maximum widths, including single-valued distributions.
  `boxplot_statistics.parquet` stores exact type-7 weighted
  quartiles and 1.5-IQR whiskers computed from counts without expanding pairs.
  `Inf` is excluded from finite distributions and annotated as Unrelated counts
  and percentages. Empty finite distributions have no violin or boxplot. Outlier
  points are omitted.

Comparisons use ascending, equally spaced N categories, linear axes, and
side-by-side final distributions and consistent colors: blue for monogamous,
vermilion for not strictly monogamous. Version-1 batches at `N_<size>/` still
produce their existing plots,
including historical odd N. They receive no invented scheme labels,
newest-cohort summaries, or comparison plots. Mixed/incomplete batches fail
preflight.

### Relationship time series and illustrative IBD lengths

The analysis adds `relationship_timeseries_n1000` at its root as PNG and
ggplot RDS. This two-panel figure shows the modal finite relationship degree
above the unrelated-pair percentage for N=1,000, with a shared generation axis
and mating-scheme legend. Batches without N=1,000 omit this figure and return
an empty `RELATIONSHIP.PLOTS` collection. Relationship statistics are retained
for every population size. The unrelated percentage uses all unordered distinct
pairs in each active rolling population, including Unrelated in the denominator.
The finite modal degree excludes zero-count bins and Unrelated. `relationship_timeseries_statistics.parquet` retains all tied
modes as a comma-separated `modal.degrees` column, the smallest in
`modal.degree`, and `NA` when there are no related pairs. The panels summarize
distributional change: a constant mode alone does not establish stabilization
of the whole distribution. New figures use F2.pdf's magenta `#BA63A6` for
monogamous and teal `#499EA2` for not strictly monogamous. Existing figures
retain their colors.

IBD simulation is an analysis-stage degree mixture, using the saved active-pair
relationship histograms. Default illustrative parameters are:

- Haploid genetic genome length `G = 250` cM (not base pairs).
- Representative meioses `m_d = d + 1` for closest-relationship degree `d`.
- Exponential segment lengths with mean `mu_d = 100 / m_d` cM.
- Expected segments per pair `lambda_d = 2 * G * 2^(-d) / mu_d`.
- Degrees 1 and 2 contribute 5 and 3.75 expected segments per pair, respectively.
- Unrelated pairs contribute zero segments.

The degree-to-meioses mapping is a pilot assumption.
[Thompson (2013)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3664843/) motivates
the exponential length and approximate count model. The pilot omits
relationship-type differences, additional ancestral paths, chromosome
boundaries, and detection error. It is not a recombination simulation of the
pedigree. Exponential lengths have no hard chromosome-length cutoff; the
250-cM genome setting neither truncates lengths nor limits the display.

For each selected generation and degree, the aggregate segment count is
`Poisson(pair.count * lambda_d)`. Lengths are generated in bounded chunks,
without constructing pair-level data. Only the union of G0–G9 and the existing
snapshots (G0, G10, G20, G30, G40, G49 by default) is simulated; shared
generations are reused. Each combination gains `ibd_first10_faceted` and
`ibd_snapshots_faceted`, both PNG and ggplot RDS. Empty panels explicitly say
that no segments were generated. A shared grid of 1-cM bins and common axes
cover both schemes and all selected generations. Bars show generated segment
counts per bin. The black overlay shows expected segment counts per bin:
`sum_d pair.count_d * lambda_d * Pr_d(bin)`, using each degree's exponential
length distribution. This expectation uses theoretical segment contributions,
independent of the generated segment total. Saved histogram tables retain
`count`, `proportion`, and `expected.proportion`, and add `expected.count`.
Axes include every simulated length and at least 99.9% of each contributing
exponential; the expected curve is not renormalized at the axis boundary.

Edit `DEFAULT.IBD.SETTINGS` at the top of
`analyze_simulated_kinship_degrees.R`, or set it before sourcing:

```r
DEFAULT.IBD.SETTINGS <- list(genome.length.cm = 250, meioses.offset = 1,
  bin.width.cm = 1, chunk.size = 100000L, seed = 2L)
source("analyze_simulated_kinship_degrees.R")
print(RELATIONSHIP.PLOTS$relationship_timeseries_n1000)
print(IBD.PLOTS[["N_1000/monogamous"]]$ibd_snapshots_faceted)
```

The separate IBD seed uses a fixed Mersenne-Twister/Inversion/Rejection RNG;
the caller's RNG kind and state are restored, including sessions without an
existing seed. The same batch, settings, and seed reproduce the same IBD tables.
Changing chunk size can change subsequent draws; it is recorded for reruns.
`RELATIONSHIP.STATISTICS`, `RELATIONSHIP.PLOTS`, `IBD`, and `IBD.PLOTS` expose
the additional results alongside all previous interactive objects. Historical
version-1 batches can also be analyzed; their scheme remains unspecified.

The analysis root also contains these Snappy Parquet tables:

| File | Contents |
| --- | --- |
| `relationship_timeseries_statistics.parquet` | Combination, scheme, population size, generation, active size, pair count, unrelated count/percentage, modal degree and all ties |
| `ibd_settings.parquet` | Genome length, meioses offset, bin width, chunk size, independent seed and RNG kinds |
| `ibd_parameters.parquet` | Degree, representative meioses, mean length and expected segments per pair; Unrelated has zero mean length and zero expected segments |
| `ibd_segment_totals.parquet` | Combination, scheme, generation, selection flags, degree parameters, pair count, expected/generated segments, generated total length in cM |
| `ibd_length_histograms.parquet` | Combination, scheme, generation, selection flags, bin edges, generated counts/proportions, expected bin probabilities/counts and panel segment totals |

**Reruns do not require pedigree resimulation.** Run the analysis-only command
above with the existing batch, or source the analysis entrypoint again. The IBD
length draws are regenerated from saved relationship counts using their separate
seed. Each rerun creates a fresh analysis directory and preserves the saved
simulation tables and previous analyses. New analysis directories contain the
combined relationship figure instead of the two separate time-series figures;
all other figures remain available.

The four existing steps/relationship static plots per combination retain
two-column facets, the manuscript theme,
percentage/log1p axes, fixed scales within each metric and `+` zero markers.
The RDS files contain ggplot objects. After copying one locally, export SVG
without simulation or nanoparquet:

```r
library(ggplot2)
plot <- readRDS("steps_first10_faceted.rds")
ggplot2::ggsave("steps_first10_faceted.svg", plot, width = 22, height = 27.5,
                units = "in", device = svglite::svglite, limitsize = FALSE)
```

Parquet creation and reading use `nanoparquet`, including metadata-only schema
and row-count checks. Final-pair parts remain bounded at 1,000,000 rows.
For inspecting large datasets, process one part at a time rather than combining
all final pairs in memory:

```r
# size.dir selects an explicit N_<size>/<scheme> directory.
parts <- list.files(file.path(size.dir, "final_pairs"),
                    pattern = "\\.parquet$", full.names = TRUE)
finite.close.count <- 0
for (part in parts) {
  pairs <- nanoparquet::read_parquet(part, col_select = "steps")
  finite.close.count <- finite.close.count +
    sum(is.finite(pairs$steps) & pairs$steps <= 2)
}
finite.close.count
```

For a numerical-only local run, `Rscript simulated_kinship_degrees.R` runs the
configured independent sizes sequentially into a new batch, without figures.
Its defaults are editable at the top of the script. Direct helper use supports
`make.degree.config(..., block.size = 512, fps = 25)` and
`run.degree.batch(config)`. Slurm supplies `--batch-dir` and a one-based
`--task-index` to run exactly one configured size/scheme combination within a
precreated batch.

### Degree pipeline verification

```sh
Rscript tests/test_degree_dependencies.R
Rscript tests/test_degree_parquet_backend.R
Rscript tests/test_dioecious.R
Rscript tests/test_degree_mapping.R
Rscript tests/test_degree_ibd.R
Rscript tests/test_degree_annotation.R
Rscript tests/test_degree_pipeline.R
Rscript tests/test_degree_entrypoints.R
bash tests/test_degree_jobs.sh
```

Tests check sex balance, valid parents, exclusivity, offspring counts, seeded
reproducibility, and both tiled metrics against an independent dense reference
through cohort expiry. They check both histogram denominators, weighted
quartiles, censoring, and historical version-1 analysis. They exercise Parquet
`Inf`, missing founder parents and large counts,
final-pair uniqueness, oversized tile chunking, failed publication, batch
validation, mocked submissions, CLI/source parity, preserved outputs, saved
plot objects and fresh-session SVG export. Test artifacts use the ignored
`tests/artifacts/` directory. Nanoparquet is required for the Parquet tests.

Local verification does not establish cluster performance. Before the production
N=1,000 pilot, validate a short array and dependent analysis job on CARC.
Runtime remains quadratic in active size per generation. Pair
tiles alone require `2 * choose(3 * N, 2)` bytes once three cohorts are active;
R objects, temporary vectors and Parquet export add overhead. Use Linux
`/usr/bin/time -v` for elapsed time and maximum resident set size, and inspect
`generations.parquet` for cumulative simulation timing. No cluster submissions
or full production runs are part of local acceptance.
