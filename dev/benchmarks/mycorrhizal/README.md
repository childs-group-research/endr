# Mycorrhizal backend investigation

On an Apple M2 Pro, small communities were fastest with a packed list of accessible stocks. Larger communities favoured different Eigen layouts as access density increased. Reusing a few identical profiles gave a further gain. Feeding had its own crossover, governed by the number of prey and the variation in preference and assimilation efficiency. The proposed backend chooses the two operations independently. [Implementation plan](../../porting/mycorrhizal-intake.md#native-plan-and-access-layouts)

## Stock access

Times are median microseconds per **full derivative** across seven matched batches on each of three fixed communities. These rows contain plants and fungi, with zero feeding links. An actor is a root system or a fungal species. Occupancy is the number of nonzero access coefficients divided by actors × stocks.

| Plants / fungi / stocks | Realised access | Packed routes | Sparse Eigen | Dense Eigen | Exact shared profiles |
|---|---|---:|---:|---:|---:|
| 2 / 2 / 3 | 58%, four actors | **0.077** | 0.105 | 0.120 | 0.087 |
| 256 / 512 / 32 | 8.6%, distinct | 10.00 | **8.55** | 11.99 | 11.59 |
| 256 / 512 / 32 | 19.3%, distinct | 16.00 | **12.02** | **12.08** | 16.95 |
| 256 / 512 / 32 | 100%, distinct | 36.30 | 42.59 | **12.11** | 36.30 |
| 256 / 512 / 32 | 100%, six profiles | 36.25 | 42.54 | 12.11 | **9.23** |
| 512 / 1,024 / 128 | 3.5%, distinct | 34.33 | **30.82** | 71.81 | 39.19 |
| 512 / 1,024 / 128 | 100%, six profiles | 243.77 | 321.90 | 72.67 | **31.21** |

At 256 plants the sparse and dense products exchanged places around one fifth occupancy. At 19.3% their paired geometric means differed by at most 3% on each seed. For the 128-stock case, sparse led at 16.7% and dense at 22.1%. Actor count and forms per class also mattered. With eight plants, 16 fungi and six stocks, sparse took 0.244 µs against 0.289 µs for packed routes at 40% occupancy. Treat these results as calibration points. [Matched derivative timings](macos-arm64/rhs.tsv.gz) · [Per-seed comparisons and intervals](macos-arm64/rhs-comparisons.tsv.gz)

Duplicate profiles paid off when sharing was extensive. Six profiles in the large, fully occupied 32-stock system required 6,560 bytes of access storage against 197,232 bytes for dense Eigen. Native preparation took 476 µs versus 69 µs, including feeding-plan construction. First LSODAR calls took 3.06 and 3.01 ms, respectively. Reusing the prepared models favoured shared profiles at 2.25 versus 2.62 ms. With one distinct profile per four actors, dense won at 11.93 versus 15.61 µs per derivative. For the distinct, fully occupied community, a reused LSODAR solve took 2.52 ms with dense versus 6.59 ms with sparse. [Measured storage](macos-arm64/accuracy.tsv.gz) · [First and reused solves](macos-arm64/solves.tsv.gz)

![Measured effects of access occupancy and consumer diets](macos-arm64/access-and-feeding.png)

Both panels use 256 plants, 512 fungi and 32 stocks. The right panel holds sparse access at 8.6%. Each consumer treatment adds 256 consumers. The darker segment times the feeding and species-loss calculation alone. The remainder is the difference from the full derivative. The bioenergetic rows use grouped feeding in this figure. The varied-links treatment varies both preference and assimilation efficiency.

## Consumers

With sparse access and grouped bioenergetic feeding, adding three prey per consumer raised the full derivative from 8.55 to 11.28 µs. At 128 prey it took 53.33 µs, of which 44.51 µs (83%) was feeding and species losses. On the same broad web, classic and linear feeding took 79.84 and 55.54 µs for the full derivative using the existing sparse implementation. Consumer and resource indices cover food-web species. Fungi remain attached to their hosts and stocks remain environmental states.

A second sweep held sparse stock access fixed and compared the package's two bioenergetic feeding implementations directly. Each cell gives **grouped / sparse** microseconds for the full derivative. Uniform means equal preferences within each consumer and constant assimilation efficiency. Varied efficiency is link-specific, including variation among consumers of the same prey.

| Bioenergetic feeding | 3 prey per consumer | 16 prey | 128 prey |
|---|---:|---:|---:|
| Uniform | 12.30 / 12.88 | 14.68 / 14.92 | 54.47 / 57.82 |
| Varied preference alone | 11.44 / 12.00 | 15.36 / 14.53 | 62.30 / 56.21 |
| Varied efficiency alone | 12.10 / 11.89 | 15.51 / 14.35 | 60.80 / 56.26 |
| Both varied | 12.25 / 11.83 | 16.00 / 14.31 | 70.30 / 56.94 |

With both coefficients varied and 128 prey, the reused LSODAR solve took 8.04 ms grouped and 6.47 ms sparse. The paired 95% intervals for the grouped/sparse derivative ratio were 1.23–1.27, 1.24–1.24 (rounded) and 1.18–1.72 across the three seeds. For reused solves the corresponding intervals were 1.18–1.33, 1.10–1.31 and 0.96–1.75. The uniform, three-prey case favoured grouped in the pooled medians. Close first-call results and the mixed intervals near crossovers warrant testing the selector on installed-package calls. [Diet sweep](macos-arm64/feeding/rhs.tsv.gz) · [Paired feeding comparisons](macos-arm64/feeding/feeding-comparisons.tsv.gz) · [Solver comparisons](macos-arm64/feeding/feeding-solve-comparisons.tsv.gz)

## Selectivity and integration

For 256 plants, 512 fungi and 256 consumers with three prey each, intermediate host selectivity raised the complete derivative from 11.28 to 17.12 µs using grouped feeding and sparse access. The probe saves each fungus's contribution by class for selective payment. Removing the largest contributor by subtraction can erase the entire root contribution. With unit root access and a fungal contribution of $10^{20}$, the host grows at essentially full saturation and its root-only saturation is $1/2$. At a funding threshold of 0.75 it should pay zero. Directly summing the remaining routes when the focal contribution exceeds half of class availability recovered the correct payment in every layout. At most one fungus per host–class pair can trigger that recomputation at a nonnegative state. [Independent hand cases](macos-arm64/analytic.tsv)

In the two-plant, two-fungus example a reused LSODAR solve took about 0.14–0.15 ms with any layout, despite a clear derivative-time difference. The 272-state grazer case illustrates another limit. Using sparse access and grouped feeding, LSODAR took 0.37 ms and made 43 native calls, while RADAU took 29.03 ms and made 323. RADAU used deSolve's default internal full Jacobian. These timings are for a short, smooth trajectory. The proposed backend retains both solvers. [Solver measurements](macos-arm64/solves.tsv.gz) · [deSolve solver reference](https://cran.r-project.org/web/packages/deSolve/refman/deSolve.html#radau)

## Installed package on macOS

The installed arm64 package completed 2,370 timed calls across 11 communities, three seeds, five randomised paired blocks and two entry paths. Before timing, each candidate and entry path reproduced the independent R driver's saved states within `1e-8 + 1e-6 * abs(reference)` and extinction dates within `1e-7`. The study used R 4.5.3, RcppEigen 0.3.4.0.2 and deSolve 1.42. [Environment](macos-arm64/package/environment.txt) · [Full call timings](macos-arm64/package/timings.tsv.gz)

Median elapsed times in milliseconds pool the 15 observations per cell. The last column uses the same built model and observation grid with the R equations.

| Community | Automatic, from specification | Automatic, reused | R, reused |
|---|---:|---:|---:|
| Two plants, two fungi, one grazer, strict payment, RADAU | 6.10 | 0.46 | 8.21 |
| 128 plants, 256 fungi, sparse access | 7.21 | 0.76 | 37.15 |
| Same dimensions, distinct dense profiles | 8.54 | 1.97 | 156.27 |
| Same dimensions, six shared dense profiles | 7.66 | 1.29 | 112.93 |
| 128 plants, 256 fungi, 64 consumers with 64 prey each | 11.88 | 1.13 | 92.93 |
| Inoculation and host extinction with LSODAR | 6.36 | 0.94 | 28.79 |

For distinct dense profiles, the three paired 95% intervals for automatic dense time divided by forced sparse time were 0.45–0.53, 0.47–0.48 and 0.46–0.48 on reuse. Six shared profiles occupied 5,024 bytes of coefficient and index storage at the first seed, compared with 98,960 bytes for dense blocks. The paired reuse intervals for broad heterogeneous diets include equality on all three seeds. The automatic rules use the small packed layout through eight actors and six stocks, shared profiles when at least 32 actors have at most one distinct row per eight actors, and dense blocks at 19% occupancy among remaining cases. Bioenergetic feeding switches to sparse for at least 16 prey per consumer on average when at least a quarter of consumer rows vary in preference or a quarter of prey vary in assimilation efficiency. The hosted release study below repeats the key workloads on Windows, Ubuntu and macOS. [Per-seed paired intervals](macos-arm64/package/comparisons.tsv.gz)

At the first seed the inoculation case required three solver segments, 104 RHS calls and 54 root calls. The selective broad-diet case used 34,304 bytes of symbiosis scratch per segment. The profiling table also gives owned native plan bytes, native preparation, R build time, segment time, driver time and the remaining public-call overhead. [Stage timings and storage](macos-arm64/package/profiles.tsv.gz)

Run `Rscript --vanilla dev/benchmarks/mycorrhizal/package.R OUTPUT` with the checkout's package installed on the library path. Add `hosted` after the output directory for the release-platform subset or `smoke` for a short driver check. The shorter smoke run uses two blocks and one seed.

## Hosted release checks on 6 December 2026

The installed package passed the full test suite on Windows, Ubuntu and
macOS with release R 4.6.2, and on Ubuntu with R 4.5.3 and R-devel.
Each job reported 23,520 passing expectations, zero skips and `Status: OK`.
The suite compares the native baseline and selective grazer communities with
the R driver and observes a host extinction using the LSODAR and RADAU
root callbacks. The first Windows package check passed, then the separate
benchmark launcher exited with code 139. Invoking the benchmark directly as
an R script completed all five jobs on the following run. [First run](https://github.com/childs-group-research/endr/actions/runs/47662758768) · [Verified run](https://github.com/childs-group-research/endr/actions/runs/47663900869) · [Check records](hosted/checks.tsv) · [Release environments](hosted/environments.txt)

Each release platform ran the same five workloads and three seeds, giving
1,110 timed public simulations and 222 numerical comparisons per platform.
The largest saved-state discrepancy was 0.000037 of its allowed error,
and the largest removal-time difference was below `5.7e-13` model time units.
The inoculation case at seed 17011 took three LSODAR segments and 104 native
RHS calls on all three platforms. [Numerical comparisons](hosted/accuracy.tsv.gz) · [Calls, stage timings and owned bytes](hosted/profiles.tsv.gz)

Median full-call times are in milliseconds. Each pair gives the first call
from a specification followed by reuse of a built model. Each median covers
the same three seeds and five paired blocks per seed.

| Workload | Windows | Ubuntu | macOS |
|---|---:|---:|---:|
| Small selective community | 12.09 / 0.94 | 8.04 / 0.63 | 11.30 / 0.74 |
| Access near the sparse–dense crossover | 14.34 / 1.65 | 12.48 / 1.48 | 13.09 / 1.34 |
| Six shared profiles | 14.98 / 2.38 | 13.48 / 1.80 | 14.54 / 2.25 |
| 64 prey per consumer, heterogeneous diets | 21.58 / 1.97 | 19.89 / 2.00 | 23.26 / 1.65 |
| Inoculation and host loss | 13.88 / 1.92 | 9.57 / 1.32 | 9.66 / 1.32 |

The six shared profiles used 5,024 bytes of coefficient and index storage on
each platform. Dense blocks for the same profiles used 98,960 bytes.
The controlled allocation failure selected sparse access for both entry
paths on every platform and seed. Near the occupancy crossover, sparse and
dense full-call times were close. We retained the local 19% cutoff, the
exact-profile sharing rule and independent feeding choice described above.
Automatic evaluation had a lower paired geometric mean than the R reference
for every seed and entry path. The per-seed 95% intervals leave the 5%
margin against the fastest native alternative unresolved across the tested
workloads. [Raw paired timings](hosted/timings.tsv.gz) · [Per-seed intervals](hosted/comparisons.tsv.gz)

## Measurement and reproduction

The primary study has 40 workloads and the feeding sweep adds 20, each with seeds 17011, 35023 and 68041. Across 5,775 timed derivative batches and 6,240 timed native integrations, every checked slope satisfied `1e-12 + 1e-9 * abs(reference)` and every saved coordinate satisfied `1e-8 + 1e-6 * abs(reference)`. The largest errors used 0.031% and 0.784% of those bounds, respectively. Five additional hand cases cover stock balance, a qualifying tie, threshold equality, graded rewards and loss of precision when removing a dominant symbiont. [Primary comparisons](macos-arm64/accuracy.tsv.gz) · [Feeding comparisons](macos-arm64/feeding/accuracy.tsv.gz)

- The probe compiles in a temporary directory using the checkout's C++17, RcppEigen and existing `feeding_flux()` and `grouped_feeding()` implementations. All four access layouts use the same growth, payment and loss calculation. The independent R evaluator constructs route withdrawals directly and uses the package's R feeding equations. Fixed-state checks include a second state, an empty stock, an absent fungus where present, and a food-web live mask. [Native probe](probe.cpp) · [R driver and independent equations](study.R)
- Each workload fixes the community and coefficients across candidates. Warmed batches rotate through four states. Seven randomised matched blocks measure microseconds per derivative, the feeding-only portion and fresh native preparation. Five randomised solver blocks time both first preparation plus solve and reuse. Numerical comparisons occur outside the timer. Per-seed intervals use paired log time ratios and Student's `t`. The raw files retain all timings, including slow blocks. [Summary script](summarise.R) · [Primary workloads](macos-arm64/workloads.tsv) · [Feeding workloads](macos-arm64/feeding/workloads.tsv)
- First preparation starts from resolved numeric R inputs. Solves call a direct native deSolve RHS over seven times from 0 to 0.6, with `rtol=1e-9` and `atol=1e-11`. The study covers LSODAR up to 1,056 states and RADAU up to 272. The largest rate-only case has 1,664 states. Public recipe resolution, extinction roots, restarts, solution assembly and final-topology reporting are timed in the installed-package study above. The memory figures count owned access buffers and indices, excluding R inputs, solver workspaces and allocator overhead. [Native integration acceptance](../../porting/mycorrhizal-intake.md#native-integration-and-acceptance)
- Measurements used an Apple M2 Pro with 32 GB, Apple clang 21 at `-O2`, single-threaded Eigen, R 4.5.3, RcppEigen 0.3.4.0.2 and deSolve 1.42. The hosted release study repeated the representative comparisons on macOS, Linux and Windows. [Environment](macos-arm64/environment.tsv) · [Eigen sparse storage](https://libeigen.gitlab.io/eigen/docs-3.4/group__TutorialSparse.html)

From the repository root, run the commands below with a fresh output directory. Append `smoke` to the first command to run three workloads and the hand cases.

```sh
Rscript --vanilla dev/benchmarks/mycorrhizal/study.R /tmp/endr-myco-study
Rscript --vanilla dev/benchmarks/mycorrhizal/study.R /tmp/endr-myco-study/feeding feeding
Rscript --vanilla dev/benchmarks/mycorrhizal/summarise.R /tmp/endr-myco-study
Rscript --vanilla dev/benchmarks/mycorrhizal/summarise.R /tmp/endr-myco-study/feeding
```
