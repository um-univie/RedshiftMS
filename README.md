<p align="center">
  <img src="logo.png" alt="RedshiftMS logo" width="440"/>
</p>

<p align="center">
  A fast, cross-platform CLI for mass spectrometry spectral clustering.
</p>

---

RedshiftMS clusters MS/MS spectra from MGF and mzML files (including folders mixing both formats) and writes the results to a CSV. It is built on top of [OxideMS](https://github.com/um-univie/OxideMS). The release workflow builds binaries for Linux, macOS, and Windows, including AVX2/AVX-512 variants for modern CPUs.

## Installation

### Pre-built binaries (recommended)

Download the binary for your platform from the [Releases](../../releases) page.

| Platform | File |
|---|---|
| Linux x86_64 | `redshift-ms-linux-x86_64` |
| Linux x86_64 (AVX2) | `redshift-ms-linux-x86_64-avx2` |
| Linux x86_64 (AVX-512) | `redshift-ms-linux-x86_64-avx512` |
| Linux aarch64 | `redshift-ms-linux-aarch64` |
| Linux aarch64 (Neoverse N1) | `redshift-ms-linux-aarch64-neoverse-n1` |
| macOS Intel | `redshift-ms-macos-x86_64` |
| macOS Apple Silicon | `redshift-ms-macos-aarch64` |
| Windows x86_64 | `redshift-ms-windows-x86_64.exe` |
| Windows x86_64 (AVX2) | `redshift-ms-windows-x86_64-avx2.exe` |

These are the current workflow's artifact names. Older releases may contain only a subset; Intel macOS is newly included in the build matrix.

Make the binary executable and optionally move it onto your `PATH`:

```bash
chmod +x redshift-ms-linux-x86_64
sudo mv redshift-ms-linux-x86_64 /usr/local/bin/redshift-ms
```

### Build from source

Requires a current stable Rust toolchain ([rustup](https://rustup.rs)) and a C
compiler for the native dependencies. On Windows, use the MSVC Rust toolchain
and Visual Studio C++ Build Tools; on macOS, install the Xcode command-line
tools. Fontconfig is no longer required by the pinned OxideMS version.

```bash
git clone https://github.com/um-univie/RedshiftMS
cd RedshiftMS
cargo build --locked --release
# binary at: target/release/redshift-ms
```

## Usage

```
redshift-ms [OPTIONS] <INPUTS>...
```

`INPUTS` can be individual MGF or mzML files or directories. A directory may
freely mix both formats and is read non-recursively. Shells such as Bash expand
globs before invoking the CLI; for Windows shells that do not expand them, pass
the directory or explicit filenames. All inputs are ingested in one parallel
pass, whether given as files or directories, including in low-memory mode.

```bash
# Single file
redshift-ms data/run1.mgf

# Multiple files
redshift-ms data/run1.mgf data/run2.mgf
redshift-ms data/*.mgf

# Entire folder
redshift-ms data/

# Shell glob
redshift-ms data/*.mgf

# Custom output and preset
redshift-ms data/ --preset metabolomics --output clusters.csv
```

## Options

| Flag | Default | Description |
|---|---|---|
| `-p, --preset` | `default` | Experiment preset: `proteomics`, `metabolomics`, `default` |
| `-o, --output` | `results.csv` | Output CSV path |
| `--emit-all` | off | Also write spectra that are in no cluster (singletons and spectra removed by the preprocessing filters), with cluster `-1` |
| `-e, --epsilon` | preset (0.3 proteomics and metabolomics, 0.1 default) | Epsilon for the clustering engine (Lower values are more accurate but limit results); overrides whichever preset was selected|
| `--hash-size` | `800` | Hash size for the engine (Higher values are more accurate)|
| `--precursor-tolerance` | `20ppm` | Precursor mass tolerance, e.g. `20ppm` or `0.02da` |
| `--fragment-tolerance` | `0.05da` | Fragment mass tolerance, e.g. `0.05da` or `10ppm` |
| `--drop-unknown-charge` | off | Drop spectra whose precursor charge is unknown (0). By default they are kept and clustered only with each other |
| `--batch-threshold` | `10000` | Spectra count above which clustering switches to sequential batches (This is purely to save memory)|
| `--approx-threshold` | `30000` | Spectra count per mass/charge partition above which approximate nearest-neighbour matching is used; `0` forces approximation for nonempty partitions |
| `--transform` | preset | Intensity transform, overrides the preset: `none`, `sqrt`, `log`, `rank` |
| `--exact` | off | Use exact matching for partitions at or below `--approx-threshold`. To avoid approximation entirely, also set that threshold at least as high as the total input spectrum count |
| `--min-shared-peaks` | `0` | Minimum fragment peaks two spectra must share to be linked, on top of the cosine threshold (0 = off) |
| `--linkage` | preset (`complete` proteomics and metabolomics, `single` default) | `single`: a chain of pairs above the similarity threshold (1 − epsilon) links spectra. `complete`: every pair within a cluster must reach it (clusters are split by complete-linkage agglomerative clustering) |
| `--linkage-similarity` | preset (`graph` proteomics and metabolomics, `exact` default) | Similarities complete linkage and `--rep-min-cosine` use. `exact`: recompute the exact cosine between all members of each cluster. `graph`: reuse the similarities computed while finding the links (unlinked pairs count as 0), no second pass |
| `--min-neighbor-overlap` | `0` | Keep a link between two spectra only if their neighbourhoods (the spectrum plus everything it is linked to) overlap by at least this fraction. Cuts chains through spectra that resemble two unrelated groups, such as chimeric spectra, so a larger epsilon holds the same purity (0 = off) |
| `--overlap-measure` | `jaccard` | What the shared neighbours are measured against. `jaccard`: all neighbours of either spectrum. `smaller`: the smaller neighbourhood, which keeps spectra on the rim of a group; use with `--min-neighbor-overlap 1` |
| `--rep-min-cosine` | off | Pick a representative (medoid) per cluster and split off members whose cosine to it is below this value; adds the `representative,rep_cosine` columns. `0` picks representatives without splitting |
| `--verbose` | `true` | Print progress and timing information |
| `--low-mem` | off | Force MGF ingestion to stream to disk, followed by clustering per partition |
| `--low-mem-threshold` | `200000` | Estimated input spectrum count above which streaming is selected automatically; `0` always selects it for MGF |
| `--spill-dir` | automatic temporary directory | Directory for streaming shards; an automatically created directory is removed on successful completion |
| `--consensus` | off | Write one consensus spectrum per cluster to this MGF path; unavailable with streaming ingestion |
| `--consensus-bin-width` | fragment tolerance in Da | Peak bin width for consensus output; ppm tolerance is converted at a reference m/z of 1000 |
| `--filter-stats` | off | Report per-stage preprocessing drop counts; unavailable with streaming ingestion |

Run `redshift-ms --help` for the complete set of preprocessing overrides.

## Output

Results are written to a CSV file with one row per clustered spectrum (per input spectrum with `--emit-all`) and the columns:

`identifier,index,title,precursor_charge,precursor_mz,retention_time,cluster`

- `identifier` is `mzspec:USI000000:<file>:scan:<SCANS>`, or `...:index:<index>` when a spectrum has no parseable scan number. Scan numbers can repeat within a file; `index`, the 0-based position of the spectrum in its file, cannot.
- `title` is the spectrum's `TITLE`, quoted if it contains a comma.
- `cluster` is `-1` for spectra in no cluster (only written with `--emit-all`).
- With `--rep-min-cosine`, `representative` is `true` for the one spectrum per cluster to search (listed first in its cluster) and `rep_cosine` is each member's cosine to it; both are empty for unclustered rows.

Low-memory ingestion (`--low-mem`, or automatically above `--low-mem-threshold`) streams MGF only; mzML input is always read in memory.

## Performance notes

- Use an **AVX2** or **AVX-512** build on modern x86 hardware for the best throughput.
- On macOS, dense matrix operations use the Accelerate framework through CBLAS.
- OxideMS has optional GPU support; it is not enabled in this CLI's builds.
- The `--approx-threshold` controls the crossover to approximate nearest-neighbour search — lower it to trade accuracy for speed on large datasets.
- Folders are ingested in parallel by default. `--batch-threshold` controls clustering batches, not the input parser.

## Development checks

```bash
cargo fmt --all -- --check
cargo test --locked --release
```

CI builds all nine release variants and runs the CLI regression tests on baseline
Linux x86_64/ARM64, macOS Intel/Apple Silicon, and Windows x86_64. Optimized CPU
variants are compiled without executing them on potentially incompatible runners.

## Roadmap

- Parsing support for **mzXML** file formats (**mzML** is already supported, mixed with `.mgf` in the same input folder).
- Extend the existing MGF streaming/partitioned clustering path to **mzML**, **consensus output**, and **per-stage filter statistics**.
- Further reduce peak memory and redundant computation in large partitions. MGF spill-to-disk ingestion and mass-windowed clustering are already implemented in OxideMS.

## License

See [LICENSE](LICENSE).
