use clap::{Parser, ValueEnum};
use mimalloc::MiMalloc;

#[global_allocator]
static GLOBAL: MiMalloc = MiMalloc;

use oxidems_lib::clustering::cluster::engine::{LinkageSimilarity, OverlapMeasure};
use oxidems_lib::clustering::cluster::experiment::SpectralExperiment;
use oxidems_lib::clustering::ms_rt::*;
use oxidems_lib::workflow::{
    DropUnknownCharge, FilterIntensityRelative, FilterMZ, KeepTopNPeaks, LogTransformIntensity,
    MassTolerance, MinMZRangeFilter, MinNumberOfPeaks, RankTransformIntensity,
    RemoveCommonContaminants, RemovePrecursor, SquareRootTransformIntensity,
};
use std::path::Path;
use std::str::FromStr;

#[derive(Parser, Debug)]
#[command(
    name = "redshift-ms",
    version,
    about = "Mass spectrometry clustering CLI"
)]
struct Args {
    /// Input files or folders (supports shell globs like data/*.mgf)
    #[arg(required = true, value_name = "INPUTS")]
    inputs: Vec<String>,

    /// Experiment preset
    #[arg(short, long, value_enum, default_value_t = Preset::Default)]
    preset: Preset,

    /// Output CSV path
    #[arg(short, long, default_value = "results.csv")]
    output: String,

    /// Optional: also write one consensus spectrum per cluster to this MGF
    /// path, reconstructed from each member's original peaks (not just the
    /// hashed vectors used for clustering). Not supported together with
    /// --low-mem yet.
    #[arg(long)]
    consensus: Option<String>,

    /// Bin width (Da) for merging member peaks into consensus peaks.
    /// Defaults to the fragment tolerance in Da if not set.
    #[arg(long)]
    consensus_bin_width: Option<f64>,

    /// Epsilon value for the clustering engine. Unset by default so each
    /// preset's own tuned epsilon (0.3 proteomics and metabolomics, 0.1 default) takes effect;
    /// passing this flag overrides whichever preset was selected.
    #[arg(short, long)]
    epsilon: Option<f32>,

    /// Hash size for the engine. Unset by default so the selected preset's
    /// own hash size takes effect; passing this flag overrides it.
    #[arg(long)]
    hash_size: Option<usize>,

    /// Precursor mass tolerance (e.g. "20ppm", "0.02 Da"). Unset by default
    /// so the selected preset's own tolerance takes effect; passing this
    /// flag overrides it.
    #[arg(long)]
    precursor_tolerance: Option<Tolerance>,

    /// Fragment mass tolerance (e.g. "0.05da", "10 ppm"). Unset by default
    /// so the selected preset's own tolerance takes effect; passing this
    /// flag overrides it.
    #[arg(long)]
    fragment_tolerance: Option<Tolerance>,

    /// Also write every spectrum that is in no cluster to the output, with
    /// cluster -1: singletons and spectra removed by the preprocessing filters.
    /// Without it, only clustered spectra are written.
    #[arg(long)]
    emit_all: bool,

    /// Drop spectra whose precursor charge is unknown (0) during
    /// preprocessing. By default they are kept and clustered only with each
    /// other.
    #[arg(long)]
    drop_unknown_charge: bool,

    /// Threshold to transition from parallelism to sequential batch parsing
    #[arg(long, default_value_t = 10000)]
    batch_threshold: usize,

    /// Threshold to start using approximate nearest neighbor matching
    #[arg(long, default_value_t = 30000)]
    approx_threshold: usize,

    /// Use exact matching instead of heuristics
    #[arg(long)]
    exact: bool,

    /// Minimum fragment peaks two spectra must share (within the fragment
    /// tolerance) to be linked, on top of the cosine threshold. 0 = off.
    #[arg(long, default_value_t = 0)]
    min_shared_peaks: usize,

    /// Pick a representative (the medoid) for every cluster and split off
    /// members whose cosine to it is below this value. Adds the columns
    /// representative,rep_cosine to the output. 0 picks representatives
    /// without splitting.
    #[arg(long)]
    rep_min_cosine: Option<f32>,

    /// How spectra are linked into clusters. single: a chain of pairs above
    /// the similarity threshold (1 - epsilon) is enough. complete: every pair
    /// in a cluster must reach it; clusters found by single linkage are
    /// split by complete-linkage agglomerative clustering. Unset: the
    /// preset's choice (complete for proteomics and metabolomics, single for
    /// the default preset).
    #[arg(long, value_enum)]
    linkage: Option<Linkage>,

    /// Similarities that complete linkage and --rep-min-cosine work on.
    /// exact: recompute the exact cosine between all members of each
    /// cluster. graph: reuse the similarities computed while finding the
    /// links, treating unlinked pairs as 0; no second pass over the peaks.
    /// Unset: the preset's choice (graph for proteomics and metabolomics,
    /// exact for the default preset).
    #[arg(long, value_enum)]
    linkage_similarity: Option<LinkageSimilarityArg>,

    /// Keep a link between two spectra only if their neighbourhoods overlap
    /// by at least this fraction (0 to 1). A spectrum's neighbourhood is
    /// itself plus the spectra it is linked to. Cuts chains through spectra
    /// that resemble two otherwise unrelated groups, such as chimeric
    /// spectra, and so allows a larger epsilon at the same purity. 0 = off.
    #[arg(long, default_value_t = 0.0, value_parser = parse_fraction)]
    min_neighbor_overlap: f32,

    /// Retention-time tolerance in seconds: spectra further apart in
    /// retention time are never linked. Unset (default) ignores retention
    /// time. Only meaningful when all inputs share one chromatography.
    #[arg(long)]
    rt_tolerance: Option<f32>,

    /// EXPERIMENTAL. Expected number of spurious links per spectrum; when
    /// set, each partition derives its own similarity threshold from its
    /// candidate count instead of using epsilon, so the false-link rate does
    /// not grow with replication depth. Unset (default) uses epsilon.
    #[arg(long)]
    adaptive_alpha: Option<f32>,

    /// Minimum neighbours (including the spectrum itself) for a DBSCAN core
    /// point. Default 2.
    #[arg(long)]
    min_neighbors: Option<usize>,

    /// Train the IVF quantizer of very dense partitions by spherical e-means
    /// for this many epochs instead of Lloyd iterations. Unset (default)
    /// uses Lloyd.
    #[arg(long)]
    ivf_emeans_epochs: Option<f32>,

    /// What the shared neighbours are measured against. jaccard: all
    /// neighbours of either spectrum. smaller: the smaller of the two
    /// neighbourhoods, which keeps spectra on the rim of a group; use it
    /// with --min-neighbor-overlap 1.
    #[arg(long, value_enum, default_value_t = OverlapMeasureArg::Jaccard)]
    overlap_measure: OverlapMeasureArg,

    /// Print debug information
    #[arg(long, default_value_t = true)]
    verbose: bool,

    /// Print a breakdown of how many spectra were dropped at each pipeline stage
    #[arg(long)]
    filter_stats: bool,

    // --- Workflow overrides ---
    /// Minimum m/z for peak filter (overrides preset FilterMZ)
    #[arg(long)]
    min_mz: Option<f64>,

    /// Maximum m/z for peak filter (overrides preset FilterMZ)
    #[arg(long)]
    max_mz: Option<f64>,

    /// Minimum relative intensity threshold as fraction of base peak, e.g. 0.01
    #[arg(long)]
    min_relative_intensity: Option<f32>,

    /// Maximum peaks to keep per spectrum
    #[arg(long)]
    top_n_peaks: Option<usize>,

    /// Minimum peaks required per spectrum (spectra below threshold discarded)
    #[arg(long)]
    min_peaks: Option<usize>,

    /// Minimum m/z range required per spectrum in Da (spectra below threshold discarded)
    #[arg(long)]
    min_mz_range: Option<f64>,

    /// Tolerance for precursor peak removal in workflow (e.g. "1.5da", "20ppm")
    #[arg(long)]
    remove_precursor_tol: Option<Tolerance>,

    /// Number of precursor isotopes to remove in workflow
    #[arg(long)]
    remove_precursor_isotopes: Option<i32>,

    /// Tolerance for common contaminant removal (e.g. "20ppm", "0.02da")
    #[arg(long)]
    contaminant_tol: Option<Tolerance>,

    /// Apply square root transform to intensities (adds to pipeline if not already present)
    #[arg(long)]
    sqrt_transform: bool,

    /// Intensity transform: overrides the preset's transform (none, sqrt, log, rank)
    #[arg(long, value_enum)]
    transform: Option<TransformKind>,

    /// Force streaming/spill-to-disk ingest on, regardless of
    /// --low-mem-threshold. Auto-generates --spill-dir if not given.
    #[arg(long)]
    low_mem: bool,

    /// Estimated spectra count above which low-mem ingest kicks in
    /// automatically (mirrors --approx-threshold). 0 always uses it.
    #[arg(long, default_value_t = 200_000)]
    low_mem_threshold: usize,

    /// Scratch dir for low-mem shard files. Use real disk, not tmpfs.
    /// Auto-generated and removed afterwards if not set.
    #[arg(long)]
    spill_dir: Option<String>,
}

/// Rough spectra count from input file sizes, no parsing pass needed.
fn estimate_total_spectra(inputs: &[String]) -> usize {
    let mut total_bytes: u64 = 0;
    for path_str in inputs {
        let path = Path::new(path_str);
        if path.is_dir() {
            if let Ok(entries) = std::fs::read_dir(path) {
                for entry in entries.flatten() {
                    let p = entry.path();
                    if p.is_file()
                        && p.extension().and_then(|e| e.to_str()).is_some_and(|e| {
                            e.eq_ignore_ascii_case("mgf") || e.eq_ignore_ascii_case("mzml")
                        })
                    {
                        total_bytes += std::fs::metadata(&p).map(|m| m.len()).unwrap_or(0);
                    }
                }
            }
        } else if path.is_file() {
            total_bytes += std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
        }
    }
    (total_bytes / oxidems_lib::io::mgf::MGF_SPECTRA_SIZE as u64) as usize
}

/// True if any input file (or spectral file inside an input folder) is not MGF.
fn has_non_mgf_input(inputs: &[String]) -> bool {
    let is_mzml = |p: &Path| {
        p.is_file()
            && p.extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("mzml"))
    };
    inputs.iter().any(|path_str| {
        let path = Path::new(path_str);
        if path.is_dir() {
            std::fs::read_dir(path)
                .map(|entries| entries.flatten().any(|entry| is_mzml(&entry.path())))
                .unwrap_or(false)
        } else {
            path.is_file() && is_mzml(path)
        }
    })
}

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum, Debug)]
enum Linkage {
    Single,
    Complete,
}

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum, Debug)]
enum OverlapMeasureArg {
    Jaccard,
    Smaller,
}

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum, Debug)]
enum LinkageSimilarityArg {
    Exact,
    Graph,
}

impl From<LinkageSimilarityArg> for LinkageSimilarity {
    fn from(similarity: LinkageSimilarityArg) -> Self {
        match similarity {
            LinkageSimilarityArg::Exact => LinkageSimilarity::Exact,
            LinkageSimilarityArg::Graph => LinkageSimilarity::Graph,
        }
    }
}

impl From<OverlapMeasureArg> for OverlapMeasure {
    fn from(measure: OverlapMeasureArg) -> Self {
        match measure {
            OverlapMeasureArg::Jaccard => OverlapMeasure::Jaccard,
            OverlapMeasureArg::Smaller => OverlapMeasure::Smaller,
        }
    }
}

fn parse_fraction(text: &str) -> Result<f32, String> {
    match text.parse::<f32>() {
        Ok(value) if (0.0..=1.0).contains(&value) => Ok(value),
        Ok(_) => Err("must be between 0 and 1".to_string()),
        Err(error) => Err(error.to_string()),
    }
}

#[derive(Copy, Clone, PartialEq, Eq, ValueEnum, Debug)]
enum TransformKind {
    None,
    Sqrt,
    Log,
    Rank,
}

#[derive(Clone, Debug)]
struct Tolerance(MassTolerance);

impl FromStr for Tolerance {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let s = s.trim();
        let split = s
            .find(|c: char| c.is_alphabetic())
            .ok_or_else(|| format!("missing unit in '{s}'; expected ppm or da"))?;
        let (num, unit) = s.split_at(split);
        let value: f64 = num
            .trim()
            .parse()
            .map_err(|_| format!("invalid number '{}' in '{s}'", num.trim()))?;
        match unit.trim().to_lowercase().as_str() {
            "ppm" => Ok(Tolerance(MassTolerance::Ppm(value))),
            "da" => Ok(Tolerance(MassTolerance::Da(value))),
            other => Err(format!(
                "unknown unit '{other}' in '{s}'; expected ppm or da"
            )),
        }
    }
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum, Debug)]
enum Preset {
    Proteomics,
    Metabolomics,
    Default,
}

fn main() {
    let args = Args::parse();

    if args.inputs.is_empty() {
        eprintln!("Error: No input files provided. Usage: redshift-ms <FILES/FOLDERS>");
        std::process::exit(1);
    }

    let start_time = std::time::Instant::now();

    // 1. Initialize Experiment based on preset
    let mut spectral_experiment = match args.preset {
        Preset::Proteomics => SpectralExperiment::proteomics(),
        Preset::Metabolomics => SpectralExperiment::metabolomics(),
        Preset::Default => SpectralExperiment::default(),
    };

    // 1b. Apply workflow overrides
    // The hasher's range must match the peak filter: it drops peaks outside
    // its own range, so a wider filter alone would change nothing.
    if args.min_mz.is_some() || args.max_mz.is_some() {
        let min = args
            .min_mz
            .unwrap_or(spectral_experiment.engine.hasher.min_mz);
        let max = args
            .max_mz
            .unwrap_or(spectral_experiment.engine.hasher.max_mz);
        spectral_experiment
            .workflow
            .replace_operation(FilterMZ::new(min, max));
        spectral_experiment.engine.set_mz_range(min, max);
    }
    if let Some(rel) = args.min_relative_intensity {
        spectral_experiment
            .workflow
            .replace_operation(FilterIntensityRelative::new(rel));
    }
    if let Some(n) = args.top_n_peaks {
        spectral_experiment
            .workflow
            .replace_operation(KeepTopNPeaks::new(n));
    }
    if let Some(n) = args.min_peaks {
        spectral_experiment
            .workflow
            .replace_operation(MinNumberOfPeaks::new(n));
    }
    if let Some(range) = args.min_mz_range {
        spectral_experiment
            .workflow
            .replace_operation(MinMZRangeFilter::new(range));
    }
    if args.remove_precursor_tol.is_some() || args.remove_precursor_isotopes.is_some() {
        let tol = args
            .remove_precursor_tol
            .map(|t| t.0)
            .unwrap_or(MassTolerance::Da(1.5));
        let iso = args.remove_precursor_isotopes.unwrap_or(0);
        spectral_experiment
            .workflow
            .replace_operation(RemovePrecursor::new(tol, iso));
    }
    if let Some(tol) = args.contaminant_tol {
        spectral_experiment
            .workflow
            .replace_operation(RemoveCommonContaminants::new(tol.0));
    }
    if args.drop_unknown_charge {
        spectral_experiment
            .workflow
            .add_operation(DropUnknownCharge::new());
    }
    if args.sqrt_transform
        && !spectral_experiment
            .workflow
            .has_operation::<SquareRootTransformIntensity>()
    {
        spectral_experiment
            .workflow
            .add_operation(SquareRootTransformIntensity::new());
    }

    // --transform overrides whatever transform the preset set. sqrt/log are monotonic,
    // so re-adding at the pipeline end is equivalent to the preset position for both
    // top-N peak selection and the downstream cosine similarity.
    if let Some(kind) = args.transform {
        spectral_experiment
            .workflow
            .remove_operation::<SquareRootTransformIntensity>();
        spectral_experiment
            .workflow
            .remove_operation::<LogTransformIntensity>();
        match kind {
            TransformKind::None => {}
            TransformKind::Sqrt => spectral_experiment
                .workflow
                .add_operation(SquareRootTransformIntensity::new()),
            TransformKind::Log => spectral_experiment
                .workflow
                .add_operation(LogTransformIntensity::new()),
            TransformKind::Rank => spectral_experiment
                .workflow
                .add_operation(RankTransformIntensity::new()),
        }
    }

    let final_output = if args.output.ends_with(".csv") {
        args.output.clone()
    } else {
        format!("{}.csv", args.output)
    };

    let estimated_spectra = estimate_total_spectra(&args.inputs);
    let mut auto_triggered = !args.low_mem
        && (args.low_mem_threshold == 0 || estimated_spectra > args.low_mem_threshold);
    // Low-mem ingestion streams MGF only; mzML would silently yield nothing.
    if (args.low_mem || auto_triggered) && has_non_mgf_input(&args.inputs) {
        if args.low_mem {
            eprintln!("Error: --low-mem only supports MGF input, but mzML input was given.");
            std::process::exit(1);
        }
        println!(
            "Warning: low-mem selected with ~{estimated_spectra} estimated spectra and --low-mem-threshold {}, but low-mem \
             ingestion only supports MGF; using normal in-memory ingestion for this mzML input.",
            args.low_mem_threshold
        );
        auto_triggered = false;
    }
    let use_low_mem = args.low_mem || auto_triggered;

    if args.consensus.is_some() && use_low_mem {
        eprintln!(
            "Error: --consensus isn't supported together with low-mem/streaming ingestion yet \
             (auto-triggered above --low-mem-threshold {}). Raise --low-mem-threshold or drop \
             --consensus.",
            args.low_mem_threshold
        );
        std::process::exit(1);
    }

    // only remove the spill dir if we generated it ourselves
    let (spill_dir_owned, cleanup_spill_dir) = if use_low_mem {
        match &args.spill_dir {
            Some(dir) => (dir.clone(), false),
            None => (
                std::env::temp_dir()
                    .join(format!("redshift-ms-spill-{}", std::process::id()))
                    .to_string_lossy()
                    .into_owned(),
                true,
            ),
        }
    } else {
        (String::new(), false)
    };

    if use_low_mem {
        if auto_triggered && args.verbose {
            println!(
                "Auto-switching to low-mem ingestion (~{estimated_spectra} estimated spectra, --low-mem-threshold {}).",
                args.low_mem_threshold
            );
        }
        if args.spill_dir.is_none() && args.verbose {
            println!(
                "No --spill-dir given, using {spill_dir_owned} (will be removed after clustering)."
            );
        }
        let spill_dir = Path::new(&spill_dir_owned);

        // set before ingest: filtered spectra are only recorded for --emit-all
        // while parsing
        spectral_experiment.emit_unclustered = args.emit_all;
        spectral_experiment.tool_version = Some(env!("CARGO_PKG_VERSION").to_string());

        // 3. Ingest Data (streaming: spills to disk as it parses, never
        // holds the whole dataset in RAM — see SpectralExperiment::ingest_file_low_mem)
        let mut mgf_files: Vec<String> = Vec::new();
        for path_str in &args.inputs {
            let path = Path::new(path_str);
            if path.is_dir() {
                if let Ok(entries) = std::fs::read_dir(path) {
                    let mut dir_files: Vec<String> = entries
                        .flatten()
                        .map(|entry| entry.path())
                        .filter(|p| {
                            p.is_file()
                                && p.extension()
                                    .and_then(|e| e.to_str())
                                    .is_some_and(|e| e.eq_ignore_ascii_case("mgf"))
                        })
                        .filter_map(|p| p.to_str().map(str::to_string))
                        .collect();
                    dir_files.sort();
                    mgf_files.extend(dir_files);
                }
            } else if path.is_file() {
                mgf_files.push(path_str.clone());
            } else if args.verbose {
                println!(
                    "Warning: Path {} is not a valid file or directory. Skipping.",
                    path_str
                );
            }
        }
        // All inputs in one parallel pass: files are mapped and parsed
        // concurrently, in bounded groups (see ingest_files_low_mem). Files
        // from a directory are taken in name order so ids do not depend on
        // directory-listing order.
        if let Err(e) = spectral_experiment.ingest_files_low_mem(&mgf_files, spill_dir) {
            eprintln!("Error: low-memory ingestion failed: {e}");
            std::process::exit(1);
        }

        if args.verbose {
            println!(
                "Ingested {} spectra in {} s. Kept {}",
                spectral_experiment.total_spectra_ingested,
                start_time.elapsed().as_secs_f32(),
                spectral_experiment.low_mem_keys.len()
            );
        }
        if args.filter_stats {
            println!(
                "--filter-stats is not available in --low-mem mode (per-stage drop counts aren't tracked on this path)."
            );
        }

        // 4. Configure Engine — identical to the normal path.
        spectral_experiment.engine.batch_size_threshold = args.batch_threshold;
        spectral_experiment.engine.approximate_threshold = args.approx_threshold;
        if let Some(eps) = args.epsilon {
            spectral_experiment.engine.epsilon = eps;
        }
        if let Some(hash_size) = args.hash_size {
            spectral_experiment.engine.set_hash_size(hash_size);
        }
        spectral_experiment.engine.exact = args.exact;
        spectral_experiment.engine.min_shared_peaks = args.min_shared_peaks;
        spectral_experiment.engine.representative_floor = args.rep_min_cosine;
        if let Some(linkage) = args.linkage {
            spectral_experiment.engine.complete_linkage = linkage == Linkage::Complete;
        }
        if let Some(similarity) = args.linkage_similarity {
            spectral_experiment.engine.linkage_similarity = similarity.into();
        }
        spectral_experiment.engine.min_neighbor_overlap = args.min_neighbor_overlap;
        spectral_experiment.engine.overlap_measure = args.overlap_measure.into();
        if args.rt_tolerance.is_some() {
            spectral_experiment.engine.rt_tolerance = args.rt_tolerance;
        }
        if args.adaptive_alpha.is_some() {
            spectral_experiment.engine.adaptive_alpha = args.adaptive_alpha;
        }
        if let Some(n) = args.min_neighbors {
            spectral_experiment.engine.min_neighbors = n;
        }
        if let Some(epochs) = args.ivf_emeans_epochs {
            spectral_experiment.engine.ivf_training =
                oxidems_lib::clustering::k_cluster_ivf::IvfTraining::EMeans { epochs };
        }
        if let Some(tol) = &args.precursor_tolerance {
            spectral_experiment.engine.mz_tolerance = tol.0;
        }
        if let Some(tol) = &args.fragment_tolerance {
            spectral_experiment.engine.set_fragment_tolerance(tol.0);
        }

        // 5. Partition, cluster per partition, and write — streamed.
        let (total_clustered, num_clusters) = spectral_experiment
            .cluster_and_write_low_mem(&final_output)
            .unwrap();

        if cleanup_spill_dir {
            std::fs::remove_dir_all(spill_dir).ok();
        }

        if args.verbose {
            println!("Completed in {:?}", start_time.elapsed());
            println!(
                "Processed a total of {} and succesfully clustered {} spectra across {} clusters",
                spectral_experiment.total_spectra_ingested, total_clustered, num_clusters
            );
        }
        return;
    }

    // set before ingest: filtered spectra are only recorded for --emit-all
    // while parsing
    spectral_experiment.emit_unclustered = args.emit_all;
    spectral_experiment.tool_version = Some(env!("CARGO_PKG_VERSION").to_string());

    // 3. Ingest Data: all inputs in one parallel pass (directories contribute
    // their spectral files, sorted by name; files are taken as given, in order).
    for path_str in &args.inputs {
        if !Path::new(path_str).exists() && args.verbose {
            println!(
                "Warning: Path {} is not a valid file or directory. Skipping.",
                path_str
            );
        }
    }
    let input_paths =
        oxidems_lib::clustering::cluster::experiment::collect_spectral_paths(&args.inputs);
    spectral_experiment.ingest_paths_parallel(input_paths);

    if args.verbose {
        println!(
            "Ingested {} spectra in {} s. Kept {}",
            spectral_experiment.total_spectra_ingested,
            start_time.elapsed().as_secs_f32(),
            spectral_experiment.spectra.len()
        );
    }

    if args.filter_stats {
        if spectral_experiment.filter_report.total_dropped() == 0 {
            println!("No spectra were filtered out during preprocessing.");
        } else {
            println!("Spectra filtered out by pipeline stage:");
            for (stage, count) in spectral_experiment.filter_report.stages() {
                println!("  {:<24} {}", stage, count);
            }
            println!(
                "  {:<24} {}",
                "total",
                spectral_experiment.filter_report.total_dropped()
            );
        }
    }

    spectral_experiment.engine.batch_size_threshold = args.batch_threshold;
    spectral_experiment.engine.approximate_threshold = args.approx_threshold;

    // 4. Configure Engine -- only override what the preset set if the user
    // explicitly passed the corresponding flag.
    if let Some(eps) = args.epsilon {
        spectral_experiment.engine.epsilon = eps;
    }
    if let Some(hash_size) = args.hash_size {
        spectral_experiment.engine.set_hash_size(hash_size);
    }
    spectral_experiment.engine.exact = args.exact;
    spectral_experiment.engine.min_shared_peaks = args.min_shared_peaks;
    spectral_experiment.engine.representative_floor = args.rep_min_cosine;
    if let Some(linkage) = args.linkage {
        spectral_experiment.engine.complete_linkage = linkage == Linkage::Complete;
    }
    if let Some(similarity) = args.linkage_similarity {
        spectral_experiment.engine.linkage_similarity = similarity.into();
    }
    spectral_experiment.engine.min_neighbor_overlap = args.min_neighbor_overlap;
    spectral_experiment.engine.overlap_measure = args.overlap_measure.into();
    if args.rt_tolerance.is_some() {
        spectral_experiment.engine.rt_tolerance = args.rt_tolerance;
    }
    if args.adaptive_alpha.is_some() {
        spectral_experiment.engine.adaptive_alpha = args.adaptive_alpha;
    }
    if let Some(n) = args.min_neighbors {
        spectral_experiment.engine.min_neighbors = n;
    }
    if let Some(epochs) = args.ivf_emeans_epochs {
        spectral_experiment.engine.ivf_training =
            oxidems_lib::clustering::k_cluster_ivf::IvfTraining::EMeans { epochs };
    }
    if let Some(tol) = &args.precursor_tolerance {
        spectral_experiment.engine.mz_tolerance = tol.0;
    }
    if let Some(tol) = &args.fragment_tolerance {
        spectral_experiment.engine.set_fragment_tolerance(tol.0);
    }

    spectral_experiment.prepare_clustering();

    // 5. Run and Write
    let clusters = spectral_experiment.cluster();

    spectral_experiment.write_results(&clusters, &final_output);

    if let Some(consensus_path) = &args.consensus {
        let bin_width =
            args.consensus_bin_width
                .unwrap_or(match spectral_experiment.engine.hasher.tolerance {
                    MassTolerance::Da(da) => da,
                    MassTolerance::Ppm(ppm) => 1000.0 * (ppm / 1_000_000.0),
                });
        match spectral_experiment.write_consensus_mgf(&clusters, consensus_path, bin_width) {
            Ok(()) => {
                if args.verbose {
                    println!("Wrote consensus spectra to {consensus_path}");
                }
            }
            Err(e) => eprintln!("Warning: failed to write consensus spectra: {e}"),
        }
    }

    if args.verbose {
        println!("Completed in {:?}", start_time.elapsed());
        println!(
            "Processed a total of {} and succesfully clustered {} spectra",
            spectral_experiment.total_spectra_ingested,
            clusters.data.len()
        );
    }
}
