use clap::{Parser, ValueEnum};
use oxidems_lib::clustering::cluster::experiment::SpectralExperiment;
use oxidems_lib::workflow::MassTolerance;
use oxidems_lib::clustering::ms_rt::*;
// ... other imports from your snippet

#[derive(Parser, Debug)]
#[command(name = "redshift-ms", version, about = "Mass spectrometry clustering CLI")]
struct Args {
    /// Experiment preset
    #[arg(short, long, value_enum, default_value_t = Preset::Proteomics)]
    preset: Preset,

    /// Input folder to ingest files from (parallel)
    #[arg(short, long)]
    folder: Option<String>,

    /// Specific MGF file to ingest
    #[arg(short, long)]
    file: Option<String>,

    /// Output CSV path
    #[arg(short, long, default_value = "results.csv")]
    output: String,

    /// Epsilon value for the clustering engine
    #[arg(short, long, default_value_t = 0.3)]
    epsilon: f32,

    /// Hash size for the engine
    #[arg(long, default_value_t = 800)]
    hash_size: usize,

    /// Mass tolerance value
    #[arg(long, default_value_t = 20.0)]
    tolerance: f64,

    /// Use PPM for tolerance (default is ppm) 
    #[arg(long, default_value_t = true)]
    ppm: bool,

    /// Filter unknown charges
    #[arg(long, default_value_t = true)]
    filter_unknown: bool,

    /// Threshold to transition from parallelism to sequential batch parsing, this is mainly for
    /// memory reasons
    #[arg(long, default_value_t = 10000)]
    batch_threshold: usize,

    /// Threshold to start using approximate nearest neighbor matching
    #[arg(long, default_value_t = 30000)]
    approx_threshold: usize,

    /// Use exact matching instead of heuristics
    #[arg(long)]
    exact: bool,
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord, ValueEnum, Debug)]
enum Preset {
    Proteomics,
    Metabolomics,
    Default,
}

fn main() {
    let args = Args::parse();
    let start_time = std::time::Instant::now();

    // 1. Initialize Experiment based on preset
    let mut spectral_experiment = match args.preset {
        Preset::Proteomics => SpectralExperiment::proteomics(),
        Preset::Metabolomics => SpectralExperiment::metabolomics(),
        Preset::Default => SpectralExperiment::default(),
    };

    // 2. Ingest Data
    if let Some(folder_path) = args.folder {
        spectral_experiment.ingest_files_parallel(&folder_path);
    }

    if let Some(file_path) = args.file {
        spectral_experiment.ingest_file(&file_path);
    }

    println!("Ingested {} spectra in {} s. Kept {}",  spectral_experiment.total_spectra_ingested, start_time.elapsed().as_secs_f32(), spectral_experiment.spectra.len());



    // 3. Configure Experiment
    spectral_experiment.filter_unknown_charge = args.filter_unknown;
    spectral_experiment.engine.batch_size_threshold = args.batch_threshold;
    spectral_experiment.engine.approximate_threshold = args.approx_threshold;

    // 4. Configure Engine
    spectral_experiment.engine.epsilon = args.epsilon;
    spectral_experiment.engine.set_hash_size(args.hash_size);
    spectral_experiment.engine.exact = args.exact;

    if args.ppm {
        spectral_experiment.engine.mz_tolerance = MassTolerance::Ppm(args.tolerance);
    } else {
        spectral_experiment.engine.mz_tolerance = MassTolerance::Da(args.tolerance);
    }

    spectral_experiment.prepare_clustering();

    // 5. Run and Write
    let clusters = spectral_experiment.cluster();
    
    // Ensure .csv extension isn't duplicated
    let final_output = if args.output.ends_with(".csv") {
        args.output
    } else {
        format!("{}.csv", args.output)
    };

    spectral_experiment.write_results(&clusters, &final_output);

    println!("Completed in {:?}", start_time.elapsed());
}
