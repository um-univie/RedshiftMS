use clap::{Parser, ValueEnum};
use oxidems_lib::clustering::cluster::experiment::SpectralExperiment;
use oxidems_lib::clustering::ms_rt::*;
use oxidems_lib::workflow::MassTolerance;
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

    /// Epsilon value for the clustering engine
    #[arg(short, long, default_value_t = 0.1)]
    epsilon: f32,

    /// Hash size for the engine
    #[arg(long, default_value_t = 800)]
    hash_size: usize,

    /// Precursor mass tolerance (e.g. "20ppm", "0.02 Da")
    #[arg(long, default_value = "20ppm")]
    precursor_tolerance: Tolerance,

    /// Fragment mass tolerance (e.g. "0.05da", "10 ppm")
    #[arg(long, default_value = "0.05da")]
    fragment_tolerance: Tolerance,

    /// Filter unknown charges
    #[arg(long, default_value_t = true)]
    filter_unknown: bool,

    /// Threshold to transition from parallelism to sequential batch parsing
    #[arg(long, default_value_t = 10000)]
    batch_threshold: usize,

    /// Threshold to start using approximate nearest neighbor matching
    #[arg(long, default_value_t = 30000)]
    approx_threshold: usize,

    /// Use exact matching instead of heuristics
    #[arg(long)]
    exact: bool,

    /// Print debug information
    #[arg(long, default_value_t = true)]
    verbose: bool,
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

    // 2. Ingest Data
    for path_str in &args.inputs {
        let path = Path::new(path_str);
        if path.is_dir() {
            spectral_experiment.ingest_files_parallel(path_str);
        } else if path.is_file() {
            spectral_experiment.ingest_file(path_str);
        } else if args.verbose {
            println!(
                "Warning: Path {} is not a valid file or directory. Skipping.",
                path_str
            );
        }
    }

    if args.verbose {
        println!(
            "Ingested {} spectra in {} s. Kept {}",
            spectral_experiment.total_spectra_ingested,
            start_time.elapsed().as_secs_f32(),
            spectral_experiment.spectra.len()
        );
    }

    // 3. Configure Experiment
    spectral_experiment.filter_unknown_charge = args.filter_unknown;
    spectral_experiment.engine.batch_size_threshold = args.batch_threshold;
    spectral_experiment.engine.approximate_threshold = args.approx_threshold;

    // 4. Configure Engine
    spectral_experiment.engine.epsilon = args.epsilon;
    spectral_experiment.engine.set_hash_size(args.hash_size);
    spectral_experiment.engine.exact = args.exact;
    spectral_experiment.engine.mz_tolerance = args.precursor_tolerance.0;
    spectral_experiment.engine.hasher.tolerance = args.fragment_tolerance.0;

    spectral_experiment.prepare_clustering();

    // 5. Run and Write
    let clusters = spectral_experiment.cluster();

    let final_output = if args.output.ends_with(".csv") {
        args.output
    } else {
        format!("{}.csv", args.output)
    };

    spectral_experiment.write_results(&clusters, &final_output);

    if args.verbose {
        println!("Completed in {:?}", start_time.elapsed());
        println!(
            "Processed a total of {} and succesfully clustered {} spectra",
            spectral_experiment.total_spectra_ingested,
            clusters.data.len()
        );
    }
}
