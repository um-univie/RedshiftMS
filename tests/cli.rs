use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

static NEXT_ID: AtomicUsize = AtomicUsize::new(0);

struct Fixture(PathBuf);

impl Fixture {
    fn new() -> Self {
        let path = std::env::temp_dir().join(format!(
            "redshift-ms-test-{}-{}",
            std::process::id(),
            NEXT_ID.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }

    fn run(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_redshift-ms"))
            .current_dir(&self.0)
            .env("RAYON_NUM_THREADS", "2")
            .args(args)
            .output()
            .unwrap()
    }

    fn write_mgf(&self) {
        fs::create_dir(self.0.join("input folder")).unwrap();
        // Directory traversal is non-recursive, even for names that look like files.
        fs::create_dir(self.0.join("input folder/nested.mgf")).unwrap();
        fs::create_dir(self.0.join("input folder/nested.mzML")).unwrap();
        fs::write(self.0.join("input folder/spectra.MGF"), MGF).unwrap();
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

const MGF: &str = "\
BEGIN IONS
TITLE=A1
PEPMASS=300.0
CHARGE=1+
SCANS=5
100.0 1000
150.0 800
200.0 600
END IONS
BEGIN IONS
TITLE=A2, copy
PEPMASS=300.0
CHARGE=1+
SCANS=5
100.0 1000
150.0 800
200.0 600
END IONS
BEGIN IONS
TITLE=B1
PEPMASS=300.0
CHARGE=1+
SCANS=1
110.0 1000
170.0 800
230.0 600
END IONS
BEGIN IONS
TITLE=B2
PEPMASS=300.0
CHARGE=1+
110.0 1000
170.0 800
230.0 600
END IONS
BEGIN IONS
TITLE=singleton
PEPMASS=900.0
CHARGE=1+
100.0 1000
150.0 800
200.0 600
END IONS
BEGIN IONS
TITLE=filtered
PEPMASS=300.0
CHARGE=1+
100.0 1000
END IONS
";

fn assert_success(output: &Output) {
    assert!(
        output.status.success(),
        "stdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

// Cluster numbers and row order are arbitrary; preserve all other CSV data.
fn normalized_rows(csv: &str) -> Vec<String> {
    let mut lines = csv.lines().filter(|line| !line.starts_with('#'));
    assert_eq!(
        lines.next(),
        Some("identifier,index,title,precursor_charge,precursor_mz,retention_time,cluster")
    );
    let mut rows: Vec<_> = lines.collect();
    rows.sort_unstable();
    let mut clusters = Vec::new();
    rows.into_iter()
        .map(|row| {
            let (metadata, cluster) = row.rsplit_once(',').unwrap();
            if cluster == "-1" {
                return row.to_string();
            }
            let index = clusters
                .iter()
                .position(|c| *c == cluster)
                .unwrap_or_else(|| {
                    clusters.push(cluster);
                    clusters.len() - 1
                });
            format!("{metadata},C{index}")
        })
        .collect()
}

#[test]
fn clustering_matches_low_mem_and_preserves_unclustered_rows() {
    let fixture = Fixture::new();
    fixture.write_mgf();
    let mut results = Vec::new();
    for extra in [vec![], vec!["--low-mem"], vec!["--low-mem-threshold", "0"]] {
        let mut args = vec![
            "input folder",
            "--preset",
            "metabolomics",
            "--epsilon",
            "0.05",
            "--exact",
            "--emit-all",
            "--spill-dir",
            "spill",
            "--output",
            "result.csv",
        ];
        args.extend(&extra);
        assert_success(&fixture.run(&args));
        results.push(normalized_rows(
            &fs::read_to_string(fixture.0.join("result.csv")).unwrap(),
        ));
        if !extra.is_empty() {
            assert!(
                fixture.0.join("spill").is_dir(),
                "streaming must use the spill directory"
            );
            fs::remove_dir_all(fixture.0.join("spill")).unwrap();
        }
    }
    assert_eq!(results[0], results[1]);
    assert_eq!(results[0], results[2]);
    let rows = &results[0];
    assert_eq!(rows.len(), 6);
    assert_eq!(rows.iter().filter(|row| row.ends_with(",-1")).count(), 2);
    assert_eq!(rows.iter().filter(|row| row.ends_with(",C0")).count(), 2);
    assert_eq!(rows.iter().filter(|row| row.ends_with(",C1")).count(), 2);
    assert!(rows.iter().any(|row| row.contains(",0,A1,1,300,")));
    assert!(
        rows.iter()
            .any(|row| row.contains(",1,\"A2, copy\",1,300,"))
    );
    assert!(
        rows.iter()
            .all(|row| row.starts_with("mzspec:USI000000:spectra:"))
    );
}

#[test]
fn consensus_writes_one_spectrum_per_cluster() {
    let fixture = Fixture::new();
    fixture.write_mgf();
    assert_success(&fixture.run(&[
        "input folder/spectra.MGF",
        "--preset",
        "metabolomics",
        "--epsilon",
        "0.05",
        "--exact",
        "--consensus",
        "consensus.mgf",
    ]));
    let consensus = fs::read_to_string(fixture.0.join("consensus.mgf")).unwrap();
    assert_eq!(consensus.matches("BEGIN IONS").count(), 2);
    assert_eq!(consensus.matches("END IONS").count(), 2);
}

#[test]
fn low_mem_rejects_mzml_including_mixed_case_directory_entries() {
    let fixture = Fixture::new();
    fixture.write_mgf();
    fs::write(fixture.0.join("input folder/run.MzML"), "").unwrap();
    for input in ["input folder/run.MzML", "input folder"] {
        let output = fixture.run(&[input, "--low-mem"]);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("only supports MGF"));
        assert!(!fixture.0.join("results.csv").exists());
    }
}

#[test]
fn consensus_rejects_explicit_and_automatic_low_mem() {
    let fixture = Fixture::new();
    fixture.write_mgf();
    for mode in [vec!["--low-mem"], vec!["--low-mem-threshold", "0"]] {
        let mut args = vec!["input folder", "--consensus", "consensus.mgf"];
        args.extend(mode);
        let output = fixture.run(&args);
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains("--consensus isn't supported"));
        assert!(!fixture.0.join("consensus.mgf").exists());
    }
}
