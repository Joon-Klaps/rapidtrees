# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
This project uses release names based on random words from [codenamegenerator.com](https://www.codenamegenerator.com/):
    - PREFIX: Microsoft Corporation
    - DICTIONARY: Snakes

## [UNRELEASED] - MICROSOFT_CORPORATION SNAKE (YYYY-MM-DD)

- ([#75](https://github.com/Joon-Klaps/rapidtrees/pull/75)) - __FEATURE__: `pairwise_rf_with_snapshots_from_newick_iter`, `pairwise_wrf_with_snapshots_from_newick_iter` and `pairwise_kf_with_snapshots_from_newick_iter` take `clade_format="clade_refs"` to return the clades as a reference table into each tree's leaf order instead of as bit-packed leaf sets.

## [0.13.0] - Cairo Cobra (2026-11-18)

- ([#58](https://github.com/Joon-Klaps/rapidtrees/pull/58)) - __FEATURE__ __BREAKING API CHANGE__: `pairwise_rf_with_snapshots_from_newick_iter`, `pairwise_wrf_with_snapshots_from_newick_iter` and `pairwise_kf_with_snapshots_from_newick_iter` return the tree-by-clade presence or branch-length matrix as compressed sparse rows instead of a dense matrix, and the RF one adds the branch lengths when called with `lengths=True`.
- ([#67](https://github.com/Joon-Klaps/rapidtrees/pull/67)) - __PERFORMANCE__: Each tree's posted splits are put in column order by a pass over the posting lists instead of a sort per tree, so laying the trees out takes linear time for all three metrics.
- ([#71](https://github.com/Joon-Klaps/rapidtrees/pull/71)) - __BUGFIX__: Collections that keep branch lengths or bipartitions (weighted RF, KF and the snapshot exports) now stop with the existing "Too many distinct splits for 32-bit split IDs" error when the pendant edges and the internal splits together outnumber a 32-bit ID, instead of silently giving two different splits the same ID.


## [0.12.1] - Anaheim Adder (2026-11-02)

- ([#65](https://github.com/Joon-Klaps/rapidtrees/pull/65)) - __BUGFIX__: Unrooted weighted RF and KF no longer drop the length of the root edge opposite a leaf, so they match phangorn on rooted trees whose root has a leaf child, and npm releases are published through trusted publishing, with provenance.

## [0.12.0] - Vienna Viper (2026-11-02)

- ([#64](https://github.com/Joon-Klaps/rapidtrees/pull/64)) - __FEATURE__ __BREAKING API CHANGE__: `io::read_trees` and `io::read_tree_file` replace `load_beast_trees`, reading trees from any reader or path and returning a `ReadTreesError` instead of printing to stderr, NEXUS trees without a `STATE_` keep their name, and a comment before a Newick tree no longer drops it.
- ([#63](https://github.com/Joon-Klaps/rapidtrees/pull/63)) - __FEATURE__: An npm package gives browser and Node users the three pairwise metrics from BEAST NEXUS or Newick text.

## [0.11.0] - Redmond Rattlesnake (2026-10-02)

- ([#44](https://github.com/Joon-Klaps/rapidtrees/pull/44)) - __PERFORMANCE__: Tree files are streamed a chunk of trees at a time instead of being read whole and copied, so memory no longer grows with the size of the input file.
- ([#45](https://github.com/Joon-Klaps/rapidtrees/pull/45)) - __PERFORMANCE__: The Python entry points pull newick strings from their iterator a chunk at a time instead of collecting every string first.
- ([#56](https://github.com/Joon-Klaps/rapidtrees/pull/56)) - __PERFORMANCE__: Trees are parsed in smaller chunks, which lowers peak memory when building collections of up to tens of thousands of taxa.
- ([#46](https://github.com/Joon-Klaps/rapidtrees/pull/46)) - __PERFORMANCE__: Splits are interned by 256 fingerprint shards in parallel instead of in one table on one thread, and the split table's key columns carry no padding.
- ([#48](https://github.com/Joon-Klaps/rapidtrees/pull/48)) - __PERFORMANCE__: Pendant edges take their leaf's index as split ID instead of going through the split table, and plain RF no longer stores them.
- ([#49](https://github.com/Joon-Klaps/rapidtrees/pull/49)) - __PERFORMANCE__: The kernels lay trees out a block at a time with posting lists sized from the split counts, and `Snapshots::into_pairwise_rf`, `into_pairwise_wrf` and `into_pairwise_kf`, used by the CLI and the matrix-only Python calls, drop each block of trees as it is laid out.
- ([#50](https://github.com/Joon-Klaps/rapidtrees/pull/50)) - __PERFORMANCE__: The weighted RF and KF sweep fills tiles of tree pairs a panel of columns at a time, so a row is read from memory once per tile instead of once per pair.
- ([#51](https://github.com/Joon-Klaps/rapidtrees/pull/51)) - __PERFORMANCE__: Trees no longer store the split IDs of their pendant edges, which are the same in every tree, only their branch lengths.
- ([#57](https://github.com/Joon-Klaps/rapidtrees/pull/57)) - __BUGFIX__: Rooted distances and exports read a tree with unary nodes, a unary root included, as the same tree without them, and rooted weighted RF and KF no longer panic on such a tree. Thanks @hongsamL for spotting!

## [0.10.0] - Surface Copperhead (2026-09-24)

- ([#29](https://github.com/Joon-Klaps/rapidtrees/pull/29)) - __FEATURE__ __BREAKING API CHANGE__: `load_beast_trees` takes an optional `Retain` argument saying whether branch lengths and bipartitions need to be kept.
- ([#30](https://github.com/Joon-Klaps/rapidtrees/pull/30)) - __PERFORMANCE__ __BREAKING API CHANGE__: The sparse backend is removed, together with `--backend` and the Rust `Backend`, `Kernel`, `Distances` and `pairwise_*_with` items.
- ([#31](https://github.com/Joon-Klaps/rapidtrees/pull/31)) - __PERFORMANCE__: Interned split IDs are no longer sorted, and per-split tree counts (`split_counts`) drive the column layout.
- ([#32](https://github.com/Joon-Klaps/rapidtrees/pull/32)) - __PERFORMANCE__ __BREAKING API CHANGE__: A streaming Newick reader builds snapshots directly, removing the phylotree dependency and `io::rename_leaf_nodes`.
- ([#35](https://github.com/Joon-Klaps/rapidtrees/pull/35)) - __PERFORMANCE__: Weighted RF and KF keep dense columns only for widely held splits and give rarely held splits posting lists, so a pair no longer sweeps every shared split.
- ([#37](https://github.com/Joon-Klaps/rapidtrees/pull/37)) - __PERFORMANCE__: `write_matrix_tsv` formats the matrix rows in parallel blocks and writes them in order.
- ([#38](https://github.com/Joon-Klaps/rapidtrees/pull/38)) - __PERFORMANCE__: RF gives rarely held splits posting lists instead of bit columns, as the weighted metrics do.
- ([#40](https://github.com/Joon-Klaps/rapidtrees/pull/40)) - __FEATURE__: `RAPIDTREES_RF_DENSE_SHARE` and `RAPIDTREES_WEIGHTED_DENSE_SHARE` override the default dense/posting boundaries without a rebuild.

## [0.9.0] - Whistler Taipan (2026-09-10)

- ([#24](https://github.com/Joon-Klaps/rapidtrees/issues/24)) - **Benchmarks:** Larger tree datasets, plus one-thread (`*_st`) variants for 1-thread-vs-1-thread comparisons.
- ([#25](https://github.com/Joon-Klaps/rapidtrees/issues/25)) - **Speed & memory (diverse tree sets):** The split between a matrix kernel (`dense`) and a sorted-list comparison (`sparse`) is back. `auto` picks whichever suits the observed number of unique bifurcations, and only refuses a dense matrix over the 5 GB memory limit.
- ([#26](https://github.com/Joon-Klaps/rapidtrees/issues/26)) - **Speed & memory:** Sort columns in dense matrix by occurence, index first and last occurence for faster sweeping.
- ([#27](https://github.com/Joon-Klaps/rapidtrees/issues/27)) - **Speed & memory (snapshot construction):** Building one tree's bipartitions ran through a thread-local `FxHashMap<usize, Bitset>` keyed by node id, costing roughly four allocations per node. It is now a flat arena indexed by node id.
- ([#28](https://github.com/Joon-Klaps/rapidtrees/issues/28)) - **Speed (snapshot construction, large taxon counts):** Splits are identified by a 128-bit XOR fingerprint instead of by their leaf set, so building a tree costs `Θ(n)` rather than `Θ(n²/64)` (10 000 taxa × 20 trees **385 → 47 ms**), at the cost of an `e²/2¹²⁹` chance that two distinct splits collide and merge.
- ([#28](https://github.com/Joon-Klaps/rapidtrees/issues/28)) - **Refactor & breaking API changes:** `snapshot.rs` is split into a `snapshot/` module, and the `.snap` format, `Bitset` and the public `Snapshots::bipartitions` are gone — replaced by an internal clade table and `Snapshots::n_distinct_splits()`, with every Python function and exported byte unchanged.

## [0.8.3] - Longhorn Sidewinder (2026-09-07)

- ([#23](https://github.com/Joon-Klaps/rapidtrees/issues/23)) - **Input formats:** `--input` now accepts plain Newick files as well as NEXUS.

## [0.8.2] - Redstone Racer (2026-09-07)

- ([#22](https://github.com/Joon-Klaps/rapidtrees/issues/22)) - **NEXUS parsing:** `tree` lines are now recognised when indented (as `ape` writes them) and when carrying the optional `*` default-tree marker (`TREE * STATE_0 = ...`). A non-empty file with no `tree` lines now reports an error naming the file instead of failing silently with a tree count.
- ([#22](https://github.com/Joon-Klaps/rapidtrees/issues/22)) - **Dependencies:** bumped to latest — notably `pyo3` 0.27 → 0.29 and `codspeed-divan-compat` 4 → 5.

## [0.8.1] - Cortana Krait (2026-09-04)

- ([#20](https://github.com/Joon-Klaps/rapidtrees/pull/20)) - **Memory (RF):** The RF matrix stays `u32` from kernel to writer instead of being built as `Vec<usize>` and widened to `f64` in `main.rs`

## [0.8.0] - 2026-08-13

- **wasm:**: Instead of calling `rayon::prelude::*` directly, it's part of `par.rs` to allow wasm compatibility.
  - **Note**: Dependency `pyhlotree-rs` is now based on a fork until [phylotree-rs#18](https://github.com/lucblassel/phylotree-rs/pull/18) lands.
- **CI**: Add `cargo check --lib --target wasm32-unknown-unknown` to the CI pipeline.
- **Speed (WRF/KF):** Both weighted metrics now skip the split columns no pair can share. `wrf_diverse` 31.5 → 2.3 ms (**14×**), `kf_diverse` 38.4 → 2.2 ms (**17×**), `wrf_similar` 3.59 → 1.0 ms (**3.5×**), `kf_similar` 3.78 → 1.0 ms (**3.8×**). RF and construction unchanged.
  - **How:** `|a − b| = a + b − 2·min(a, b)` puts WRF in RF and KF's `selfᵢ + selfⱼ − 2·shared` form (the 0.7.0 note denying this was wrong), so splits only one tree holds can be dropped: 47 995 columns → 2 572 on the diverse bench shape, 38.4 → 2.1 MB. Identical trees still cancel to exactly `0.0`. WRF assumes non-negative branch lengths.
- **Validation:** Unchanged against R phangorn on four 162-taxon BEAST HIV sets, all three metrics. A new randomized differential test checks the backends against a naive test-only oracle.
- **API (Rust, breaking):** Removed the per-pair `rf_distance` / `wrf_distance` / `kf_distance` — a second implementation nothing ran. The entire collection of snapshots is now only allowed in the `*_distance` functions. `Snapshot` is no longer exported and `Snapshot::from_newick` is gone.
- **Speed (other):** `build_branch_length_matrix` writes bytes straight out, halving its allocation. `fill_symmetric` mirrors in 64×64 tiles rather than writing down a column.
- **Build:** Dropped the unused `itertools` dev-dependency.

## [0.7.1] - 2026-06-05

- **Memory (snapshot construction):** `Snapshots::from_newick_iter` now interns bipartitions incrementally, parsing trees in bounded parallel chunks (~256 MiB of raw bitsets at a time) and folding each chunk into the split-ID table before the next is parsed. Previously every tree's raw, un-deduplicated `Vec<Bitset>` was held in memory at once, so peak construction memory could be ~15× the deduplicated result (e.g. 4.4 GB peak for a 287 MB result at 2000 taxa × 5000 trees) and OOM-killed large runs. Split IDs are still assigned in tree-index order, so results are byte-identical. No Python API change.
- **CI:** `setup-pixi` steps now pass `cache: true` across all jobs (~60–90 s saved per run) and pin the pixi version for reproducibility. The Python-test and coverage jobs invoke their `pixi run` tasks directly (`test-python` / `test-python-cov`); the editable `rapidtrees` install is re-synced on each `pixi run`, rebuilding the extension from current source via maturin's isolated PEP 517 build (so maturin need not be a declared environment dependency). Redundant `cargo build` steps removed from the Rust-test job.

## [0.7.0] - 2026-06-04

- **Speed (RF/WRF/KF):** All three pairwise metrics now run on a dense, contiguous-row backend instead of the per-pair sorted-merge, sharing one parallel upper-triangle driver.
  - **RF** is reformulated as `RF(i,j) = aᵢ + aⱼ − 2·G[i][j]`, where the shared-split count `G` is `popcount(Pᵢ & Pⱼ)` over packed `u64` bit-rows. Splits present in every tree (the "universal" columns, which always include the pendant edges) cancel exactly in RF and are dropped before packing, shrinking the rows. Results are byte-identical to the old merge. On posterior-like samples (many near-identical trees) this is ~15× faster.
  - **KF** uses the same shape with branch lengths: `KF(i,j) = sqrt(‖wᵢ‖² + ‖wⱼ‖² − 2·⟨wᵢ,wⱼ⟩)`, where the shared term is the dot product of two length rows — the weighted echo of RF's shared-split popcount. A near-zero clamp guards the square root; results match the old merge within floating-point tolerance (verified to <1e-12 on real 162-taxon trees).
  - **WRF** (`Σ |wᵢ − wⱼ|`) has no inner-product shortcut — an absolute difference doesn't factor into a matrix product — so it sweeps the two dense length rows directly. Same column order as the merge, so results are effectively identical, with better cache behaviour and vectorisation.
  - The earlier dense-vs-merge gate is removed: rapidtrees targets similar-tree MCMC sets where the dense backend always wins, so the metrics commit to it unconditionally (the unused merge functions are deleted). The non-export WRF/KF Python paths also release the bipartition table before the O(n²) loop, matching the RF path's memory saving. ([#14](https://github.com/Joon-Klaps/rapidtrees/pull/14))
- **API (Rust):** Unified each metric's two `Snapshots` methods into one. `pairwise_rf`/`pairwise_wrf`/`pairwise_kf` now take a `progress: Option<&AtomicUsize>` argument (`None` to skip progress tracking, `Some(counter)` to report it), and the separate `pairwise_*_counted` methods are removed. This is a breaking change for direct Rust callers only — **the Python API is unchanged** (the `pairwise_*_from_newick_iter` bindings keep identical signatures). ([#14](https://github.com/Joon-Klaps/rapidtrees/pull/14))
- **Memory:** Reduced the RAM footprint of `Snapshots`, targeting the large-tip regime (≤5000 trees, 10,000+ tips). Two changes: (1) removed the never-read `bipartition_index` field, which stored a second full copy of every unique bipartition bitset (~`U × ceil(tips/64) × 8` bytes; GB-scale at high tip counts) — interning now dedups via a `hashbrown::HashTable<u32>` that keeps exactly one copy of each bitset; (2) RF-only paths no longer store per-tree branch lengths, and the non-export RF path also releases the bipartition table before the pairwise loop. No Python API change. ([#13](https://github.com/Joon-Klaps/rapidtrees/pull/13))

## [0.6.0] - Powershell Cobra (2026-05-28)

- Added `rapidtrees.ProgressCounter` — a lock-free, Python-facing handle for observing live progress of a pairwise distance call. Instantiate one, pass it as `progress=` to any of the six `pairwise_*_from_newick_iter` functions, and read `.value()` / `.total()` / `.fraction()` from another Python thread while the call blocks. The GIL is released for the duration of the rayon loop only when a counter is supplied; passing `None` (the default) preserves the original zero-overhead, GIL-held behaviour. Reading is a single atomic load (~1 ns) — no callback, no GIL acquisition from Rust, no monitor thread. ([#12](https://github.com/Joon-Klaps/rapidtrees/pull/12))
- CLI: when stderr is a TTY and `--quiet` is not set, the `rapidtrees` binary now renders a live progress bar to stderr during pairwise distance computation (e.g. `[█████████░░░░░] 64.2% (3211/5000 pairs, ETA 4.1s)`). Piped/redirected runs are unaffected — the bar auto-suppresses when stderr is not a terminal.

## [0.5.1] - 0.5.1 - Azure Mamba (2026-05-12)

- wRF and KF distances now match phangorn ([#9](https://github.com/Joon-Klaps/rapidtrees/pull/9)).
- include tests for load_beast_raw in io.rs ([#10](https://github.com/Joon-Klaps/rapidtrees/pull/10)).
- Add `pairwise_wrf_with_snapshots_from_newick_iter` and `pairwise_kf_with_snapshots_from_newick_iter`. Instead of absence-presence matrix for every bipartition, `branch_length_bytes` field is a flat `float64` matrix of shape `(n_trees, n_bip)` where entry `[i, j]` is the branch length of edge `j` in tree `i` (0.0 if absent). ([#11](https://github.com/Joon-Klaps/rapidtrees/pull/11))

## [0.5.0] - Obsidian Sidewinder (2026-05-11)

- Add `bipartition_clade_bytes: bytes` in the return value of `pairwise_rf_with_snapshots_from_newick_iter` ([#8](https://github.com/Joon-Klaps/rapidtrees/pull/8)). The new field is a packed bitmask buffer of shape `(n_bip, ceil(n_leaves/8))` — decode with `np.unpackbits(..., bitorder='little')`. This representation is more compact (up to 16× smaller for large trees) and has zero Python object overhead.


## [0.4.0] - Xbox Treeboa (2026-05-01)

- Interned snapshots for faster RF by @hongsamL in https://github.com/Joon-Klaps/rapidtrees/pull/4
- Export tree snapshots by @Joon-Klaps in https://github.com/Joon-Klaps/rapidtrees/pull/3

## [0.3.0] - Gale Sidewinder (2026-03-03)

Release with API changes for compatibility with `treetracer`

## [0.2.1] - Slate King Cobra (2025-11-16)

### Changed

#### Performance Improvements 🚀

- **Major algorithmic optimization**: Replaced HashMap/HashSet-based intersection with sorted merge algorithm for distance calculations
  - Direct array indexing instead of HashMap lookups (10-20× faster for branch length access)
  - Performance: ~2.3M tree comparisons/second on ZIKA dataset (283 taxa, 4000 trees, ~8M comparisons)
  - All three distance metrics (RF, Weighted RF, KF) now complete in ~3.5 seconds, and are deterministic

- **Optimized data structures**:
  - `TreeSnapshot` now uses `Vec<Bitset>` instead of `HashSet<Bitset>` for partitions (sorted for merge)
  - Parallel vectors for partitions and branch lengths instead of `HashMap<Bitset, f64>`
  - Switched to `FxHashMap` from `rustc-hash` crate for remaining hash operations (faster than std HashMap)

- **Added `#[inline]` annotations** to critical distance calculation functions for better compiler optimization

#### Bug Fixes 🐛

- Fixed BEAST tree name parsing in `io.rs`:
  - Previously only extracted state numbers, now properly extracts full tree names
  - Handles various BEAST tree name formats (e.g., `classic2_STATE_968940000`, `STATE_8500000`)

### Added

- Updated pre-commit configuration

## [0.1.0] - Aero Boa (Initial Release)

Initial release with basic functionality for computing phylogenetic tree distances:

- Robinson-Foulds distance
- Weighted Robinson-Foulds distance
- Kuhner-Felsenstein distance
- BEAST/NEXUS file format support
- Python API via maturin

