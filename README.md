<p align="center">
  <img src="logo.png" alt="RedshiftMS logo" width="440"/>
</p>

<p align="center">
  A fast, cross-platform CLI for mass spectrometry spectral clustering.
</p>

---

RedshiftMS clusters MS/MS spectra from MGF files (and folders of MGF files) and writes the results to a CSV. It is built on top of [oxidems-lib](https://github.com/um-univie/oxidems-lib) and ships pre-built binaries for Linux, macOS, and Windows — including AVX2/AVX-512 variants for modern CPUs.

## Installation

### Pre-built binaries (recommended)

Download the binary for your platform from the [Releases](../../releases) page.

| Platform | File |
|---|---|
| Linux x86_64 | `redshiftms-linux-x86_64` |
| Linux x86_64 (AVX2) | `redshiftms-linux-x86_64-avx2` |
| Linux x86_64 (AVX-512) | `redshiftms-linux-x86_64-avx512` |
| Linux aarch64 | `redshiftms-linux-aarch64` |
| Linux aarch64 (Neoverse N1) | `redshiftms-linux-aarch64-neoverse-n1` |
| macOS Intel | `redshiftms-macos-x86_64` |
| macOS Apple Silicon | `redshiftms-macos-aarch64` |
| Windows x86_64 | `redshiftms-windows-x86_64.exe` |
| Windows x86_64 (AVX2) | `redshiftms-windows-x86_64-avx2.exe` |

Make the binary executable and optionally move it onto your `PATH`:

```bash
chmod +x redshiftms-linux-x86_64
sudo mv redshiftms-linux-x86_64 /usr/local/bin/redshift-ms
```

### Build from source

Requires a Rust toolchain ([rustup](https://rustup.rs)) and, on Linux,
`pkg-config` plus the fontconfig development headers — the plotting support in
the underlying OxideMS library links against fontconfig:

```bash
# Debian / Ubuntu
sudo apt install pkg-config libfontconfig-dev
# Fedora / RHEL
sudo dnf install pkgconf-pkg-config fontconfig-devel
```

macOS ships fontconfig via Homebrew (`brew install pkg-config fontconfig`).

```bash
git clone https://github.com/um-univie/RedshiftMS
cd RedshiftMS
cargo build --release
# binary at: target/release/redshift-ms
```

## Usage

```
redshift-ms [OPTIONS] <INPUTS>...
```

`INPUTS` can be individual MGF or mzML files, directories, or shell globs — a directory may freely mix both formats. Directories are ingested in parallel.

```bash
# Single file
redshift-ms data/run1.mgf

# Multiple files
redshift-ms data/run1.mgf data/run2.mgf
or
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
| `-e, --epsilon` | preset (0.05 proteomics, 0.5 metabolomics, 0.1 default) | Epsilon for the clustering engine (Lower values are more accurate but limit results); overrides whichever preset was selected|
| `--hash-size` | `800` | Hash size for the engine (Higher values are more accurate)|
| `--precursor-tolerance` | `20ppm` | Precursor mass tolerance, e.g. `20ppm` or `0.02da` |
| `--fragment-tolerance` | `0.05da` | Fragment mass tolerance, e.g. `0.05da` or `10ppm` |
| `--drop-unknown-charge` | off | Drop spectra whose precursor charge is unknown (0). By default they are kept and clustered only with each other |
| `--batch-threshold` | `10000` | Spectra count above which clustering switches to sequential batches (This is purely to save memory)|
| `--approx-threshold` | `30000` | Spectra count above which approximate nearest-neighbour matching is used |
| `--transform` | preset | Intensity transform, overrides the preset: `none`, `sqrt`, `log`, `rank` |
| `--exact` | off | Force exact matching (disables hashing below the approx-threshold, to disable approximation set the approx-threshold to 0) |
| `--min-shared-peaks` | `0` | Minimum fragment peaks two spectra must share to be linked, on top of the cosine threshold (0 = off) |
| `--linkage` | `single` | `single`: a chain of pairs above the similarity threshold (1 − epsilon) links spectra. `complete`: every pair within a cluster must reach it (clusters are split by complete-linkage agglomerative clustering on the exact cosine) |
| `--rep-min-cosine` | off | Pick a representative (medoid) per cluster and split off members whose cosine to it is below this value; adds the `representative,rep_cosine` columns. `0` picks representatives without splitting |
| `--verbose` | `true` | Print progress and timing information |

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
- On macOS, cblas is linked and uses AMX and the GPU automatically for even faster clustering.
- GPU support for other platforms is available through oxidems-lib but is not stable yet due to issues with wgpu.
- The `--approx-threshold` controls the crossover to approximate nearest-neighbour search — lower it to trade accuracy for speed on large datasets.
- Folders are ingested in parallel by default; the `--batch-threshold` controls when the parser falls back to sequential batching.

## Roadmap

- Parsing support for **mzXML** file formats (**mzML** is already supported, mixed with `.mgf` in the same input folder).
- **Streamed clustering** to reduce peak memory usage.
- **Windowed clustering** to reduce redundant computation on large datasets.

## License

See [LICENSE](LICENSE).
