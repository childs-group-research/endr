# Compiled backend timings

The mycorrhizal investigation compares stock-access layouts and feeding costs using a developer probe of the proposed growth law. It includes paired measurements, solver checks and a separate diet sweep. [Mycorrhizal backend investigation](mycorrhizal/README.md)

The study compares complete calls to `simulate_model()` from a fixed specification and from an already prepared model. It times automatic selection, each eligible native kernel and the pre-refactor R implementation at `6eeb68a`. The reference runs in its own R process. The timer starts inside that process, after the input has arrived. Final-topology reporting runs for every candidate with its console output suppressed.

## Results on 5 December 2026

All 214 workloads passed, covering 593 native candidate and web combinations and 8,070 timed public calls. The largest saved-state discrepancy used 20.72% of its coordinate's tolerance, on the 256-species, 16-pool dense web at seed 68041. The largest derivative discrepancy used 0.034% of its tolerance. Removal identities matched throughout and the largest removal-time difference was `2.94e-15`. Four representative regenerated inputs reproduced their archived initial values, topologies, layer data and realised parameters exactly. [Numerical comparisons](macos-arm64/accuracy.tsv)

The machine was an Apple M2 Pro with 8 performance cores, 4 efficiency cores and 32 GB of memory, running macOS 26.7.3, Apple clang 21.0.0 with `-O2`, R 4.5.3, deSolve 1.42 and R's single-threaded reference BLAS. Each native run used the registered RHS and its solver-specific native root adapter. [Build and package versions](macos-arm64/environment.tsv)

The table gives geometric-mean milliseconds for the 512-species discovery webs at seed 17011. Each pair is a first run and a reused model. The handoff measurements used the same host configuration. [Paired results for every workload](macos-arm64/comparisons.tsv) · [Within-block measurements](macos-arm64/timings.tsv.gz) · [Handoff measurements](../porting/compiled-backend.md#performance-evidence)

| Feeding law and trophic density | Auto kernel | This build (ms) | R reference (ms) | Handoff (ms) |
|---|---|---:|---:|---:|
| Bioenergetic, three links/species | Grouped | 42.8 / 8.6 | 115.1 / 88.7 | 46.3 / 9.9 |
| Bioenergetic, 15% | Grouped | 95.7 / 45.2 | 920.8 / 877.6 | 107.4 / 53.6 |
| Linear, three links/species | Sparse | 44.2 / 11.6 | 93.3 / 50.6 | 47.9 / 7.8 |
| Linear, 15% | Dense | 82.2 / 30.4 | 368.3 / 319.2 | 97.3 / 32.2 |
| Classic with four layers, three links/species | Sparse | 52.5 / 15.0 | 270.8 / 227.0 | 68.7 / 22.0 |
| Classic with four layers, 15% | Sparse | 187.1 / 126.0 | 2,527.1 / 2,410.6 | 195.6 / 145.2 |

Across the 104 headline settings, the geometric mean of auto/fastest was 1.008 on first runs and 1.015 on reuse. Across all 214 settings, the paired upper bound certified the 5% margin in 50 first-run and 91 reuse comparisons. The other intervals crossed 1.05. At 64 species and 12% connectance with dense producer competition (seed 59009), automatic sparse reuse took 1.878 ms against 1.739 ms for forced dense, ratio 1.080 (95% interval 1.044–1.117). The separate profile measured 1.03 ms against 0.89 ms in integration with 225 RHS calls and 191 root calls for both. At 512 species with three links per species, one linear auto reuse took 56.6 ms and the other four took 7.0–9.3 ms. All five observations contribute to its 11.6 ms geometric mean. [Paired intervals](macos-arm64/comparisons.tsv) · [Timing breakdowns](macos-arm64/profiles.tsv)

The 512-species, 15%-connectance linear first-run profile spent 51.7 ms in the R build, including 27.6 ms in trophic levels, then 1.80 ms preparing 2,276,460 bytes of native storage. Integration took 15.8 ms and the time outside build and integration was 15.1 ms. At 8% connectance (seed 41081), dense producer competition raised the signed occupancy from 16.05% to 22.25% and switched automatic selection from sparse to dense. [Storage and solver profiles](macos-arm64/profiles.tsv)

## Hosted release comparisons

On 5 December 2026, macOS, Windows and Ubuntu runners measured three fixed linear webs at seed 41081 with R 4.6.2, deSolve 1.42 and RcppEigen 0.5.0.1-1. All 360 timed public calls and the 27 native candidate comparisons passed their numerical checks. Each native solve used the registered LSODAR callbacks. The largest saved-state discrepancy was `6.86e-8` times its coordinate's tolerance. R did not identify the BLAS library on Windows. [Workflow run](https://github.com/childs-group-research/endr/actions/runs/47548343230) · [Runner and package versions](hosted/environment.tsv) · [Numerical comparisons](hosted/accuracy.tsv)

Each cell gives geometric-mean milliseconds for an automatic first run / model reuse over five matched blocks. The headings give the occupancy of the signed interaction matrix. At 512 species, dense producer competition raised occupancy to 22.25% on a web with 8% trophic connectance. The dense plan retained 2,203,060 bytes on all three runners. [Paired intervals and R reference times](hosted/comparisons.tsv) · [Raw timings](hosted/timings.tsv.gz) · [Storage and solver profiles](hosted/profiles.tsv)

| Release runner | 128 species, 16.20%, sparse | 128 species, 24.19%, dense | 512 species, 22.25%, dense |
|---|---:|---:|---:|
| macOS arm64 | 22.38 / 8.33 | 22.06 / 7.53 | 181.46 / 56.12 |
| Windows x86-64 | 20.50 / 7.04 | 24.68 / 6.91 | 129.05 / 57.54 |
| Ubuntu x86-64 | 28.86 / 8.66 | 28.71 / 8.15 | 99.78 / 39.55 |

The paired interval established the 5% margin for Windows reuse at 128 species and 24.19% occupancy. On macOS, reuse of that same web took 7.53 ms with automatic dense selection and 5.62 ms with forced sparse (ratio 1.340, 95% interval 1.074–1.671). Both profiles counted 217 RHS calls and 187 root calls. The sparse plan retained 62,220 bytes and the dense plan retained 145,212 bytes. The other 16 intervals include the 1.05 threshold. The automatic geometric mean was faster than the R reference in every first-run and reuse comparison. [Paired results](hosted/comparisons.tsv) · [Component timings](hosted/profiles.tsv)

## Reproducing a run

Use an optimised installed build and an R library containing the reference revision. The driver needs the development dependency `callr`. The commands below use two temporary libraries and run from the repository root. Preserve the resulting study directory to review or resume a run.

```sh
study=$(mktemp -d)
mkdir -p "$study/reference" "$study/reference-lib" "$study/native-lib"
git archive 6eeb68a DESCRIPTION LICENSE NAMESPACE R man | tar -xf - -C "$study/reference"
R CMD INSTALL -l "$study/reference-lib" "$study/reference"
R CMD INSTALL --preclean -l "$study/native-lib" .
R_LIBS="$study/native-lib" Rscript --vanilla dev/benchmarks/compiled-backends.R \
  "$study/reference-lib" "$study/results"
```

An optional third argument filters case IDs by regular expression. For example, `'^linear-diag-128-pct(08|12)-41081|^linear-dense_comp-512-pct08-41081'` selects cases around the density cutoff and a larger allocation. A completed case is checkpointed after all accuracy checks and matched blocks pass. A fresh output directory starts an independent run. Setting `ENDR_STUDY_ARCHIVES` to the directory containing the two handoff archives uses their frozen specifications and initial values wherever available. The bundled input generator follows the same draw order. [Driver](compiled-backends.R) · [Model inputs](inputs.R)

## Measurements

- Each case uses a fixed web, coefficients, initial state and solver method. The observation grid is 0 to 20 by 0.25 with extinction enabled, relative tolerance `1e-8` and absolute tolerance `1e-14`. The scheduled removal at 7.375 targets the final species. Crossing cases also start the first producer at 1.5 with a threshold of 1.45 and require the R reference to record its continuous removal.
- The driver warms each candidate and entry path before five matched blocks. Within each block it randomises the order of both factors. The timer includes solver integration, validation, output construction and the final topology calculation. Numerical comparisons and communication with the reference process occur outside the timer.
- Each native solve must invoke both registered callbacks. The driver checks the effective kernel, time grid, status, state labels and removal identities against the R reference. Bounds are `1e-12 + 1e-9 * abs(reference)` on fixed-state derivatives, `1e-8 + 1e-6 * abs(reference)` on every saved coordinate and absolute `1e-7` on removal times.
- Within each web and entry path, elapsed milliseconds are geometric means. The comparator is the fastest eligible forced native kernel by geometric mean. The paired 95% interval is the Student-t interval on five within-block log ratios, transformed back to ratios. The 5% margin is certified only where the upper limit is at most 1.05. Topology seeds remain separate.
- A separate worker profiles a warmed first call. It records R build time excluding native preparation, the trophic-level solve within that R build, native preparation time, integration time including restarts, and elapsed time outside build and integration. Final topology time is part of that last figure. The native byte count covers the prepared model's objects and owned coefficient/index storage. Segment workspaces, R objects and allocator overhead are excluded.

## Prepared storage

On the arm64 build, the 128-producer dense fixture retains 137,732 bytes with either zero or 16,384 signed entries. Before the sparse buffers were released, the fully occupied case retained 530,948 bytes. Both fixtures store the same 128 × 128 dense matrix dimensions. The regression test compares byte counts within each installed build so it also covers platforms with different object sizes. [Storage test](../../tests/testthat/test-backends.R)
