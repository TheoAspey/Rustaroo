//! Main Rustaroo CLI
//!

use anyhow::{Context, Result};
use clap::Parser;
use rayon::prelude::*;
use rustaroo::*;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Instant;

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

#[derive(Debug, Clone, Copy, PartialEq)]
enum CleanMode {
    Strict,
    Moderate,
    Sensitive,
}

impl std::str::FromStr for CleanMode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_lowercase().as_str() {
            "strict" => Ok(Self::Strict),
            "moderate" => Ok(Self::Moderate),
            "sensitive" => Ok(Self::Sensitive),
            _ => Err(format!("Unknown mode: {}", s)),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum RefindMode {
    Default,
    Strict,
    Off,
}

impl std::str::FromStr for RefindMode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_lowercase().as_str() {
            "default" => Ok(Self::Default),
            "strict" => Ok(Self::Strict),
            "off" => Ok(Self::Off),
            _ => Err(format!("Unknown refind mode: {}", s)),
        }
    }
}

#[derive(Parser, Debug)]
#[command(name = "rustaroo")]
#[command(about = "An updated pipeline for pangenome investigation", long_about = None)]
#[command(version = rustaroo::VERSION)]
struct Args {
    /// Input GFF3 files (usually output from Prokka)
    #[arg(short = 'i', long, required = true, num_args = 1..)]
    input: Vec<PathBuf>,

    /// Output directory
    #[arg(short = 'o', long)]
    out_dir: PathBuf,

    /// Keep only rustaroo.log, pan_genome_reference.fa, and gene_presence_absence.csv
    #[arg(long, conflicts_with = "keep_temp")]
    minimal: bool,

    /// Stringency mode (strict/moderate/sensitive)
    #[arg(long = "clean-mode")]
    mode: CleanMode,

    /// Remove annotations that don't conform to Prokka format
    #[arg(long)]
    remove_invalid_genes: bool,

    /// Sequence identity threshold
    #[arg(short = 'c', long)]
    threshold: Option<f64>,

    /// Protein family sequence identity threshold
    #[arg(short = 'f', long)]
    family_threshold: Option<f64>,

    /// Length difference cutoff
    #[arg(long)]
    len_dif_percent: Option<f64>,

    /// Length difference cutoff at gene family level
    #[arg(long, default_value = "0.0")]
    family_len_dif_percent: f64,

    /// Don't split paralogs
    #[arg(long)]
    merge_paralogs: bool,

    /// Search radius for refinding genes (nucleotides)
    #[arg(long, default_value = "5000")]
    search_radius: usize,

    /// Proportion of gene required to match when refinding
    #[arg(long, default_value = "0.2")]
    refind_prop_match: f64,

    /// Refind mode
    #[arg(long = "refind-mode", default_value = "default")]
    refind_mode: RefindMode,

    /// Break equal-support refinding overlaps by node creation order, newest first
    #[arg(long)]
    refind_creation_order: bool,

    /// Minimum cluster size to keep trailing genes
    #[arg(long)]
    min_trailing_support: Option<usize>,

    /// Number of times to trim low support trailing nodes
    #[arg(long)]
    trailing_recursive: Option<usize>,

    /// Minimum edge support threshold
    #[arg(long)]
    edge_support_threshold: Option<usize>,

    /// Length outlier support proportion
    #[arg(long, default_value = "0.1")]
    length_outlier_support_proportion: f64,

    /// Remove genes by consensus
    #[arg(long)]
    remove_by_consensus: Option<bool>,

    /// Number of CPU threads to use
    #[arg(short = 't', long, default_value = "1")]
    threads: usize,

    /// Verbose output
    #[arg(long)]
    verbose: bool,

    /// Quiet mode
    #[arg(long)]
    quiet: bool,

    /// Aligner for MSA (mafft/prank)
    #[arg(short = 'a', long, default_value = "mafft")]
    aligner: String,

    /// Skip core gene alignment
    #[arg(long)]
    skip_core_aln: bool,

    /// Genetic code table (default: 11)
    #[arg(long, default_value = "11")]
    codon_table: usize,

    /// Keep temporary files
    #[arg(long)]
    keep_temp: bool,

    /// Write mutation_codes.tsv: MutCode edits of every member against its family reference
    #[arg(long)]
    mut_code: bool,
}

struct RunLog {
    file: std::fs::File,
    console: bool,
    error: Arc<parking_lot::Mutex<Option<io::Error>>>,
}

impl Write for RunLog {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if let Err(error) = self.file.write_all(buf) {
            // env_logger cannot return sink errors to the caller.
            self.error.lock().get_or_insert(error);
        }
        if self.console {
            io::stderr().write_all(buf)?;
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

fn main() -> Result<()> {
    let args = Args::parse();
    if args.threads == 0 {
        anyhow::bail!("--threads must be greater than zero");
    }

    let log_path = args.out_dir.join("rustaroo.log");
    let log_error = Arc::new(parking_lot::Mutex::new(None));
    if args.minimal || args.verbose || !args.quiet {
        let mut logger = env_logger::Builder::from_default_env();
        logger.filter_level(if args.verbose {
            log::LevelFilter::Debug
        } else {
            log::LevelFilter::Info
        });
        if args.minimal {
            std::fs::create_dir_all(&args.out_dir)?;
            logger
                .write_style(env_logger::WriteStyle::Never)
                .target(env_logger::Target::Pipe(Box::new(RunLog {
                    file: std::fs::File::create(&log_path)
                        .with_context(|| format!("Creating {}", log_path.display()))?,
                    console: args.verbose || !args.quiet,
                    error: Arc::clone(&log_error),
                })));
        }
        logger.init();
    }

    let result = run(&args);
    if args.minimal {
        if let Err(error) = &result {
            log::error!("{error:#}");
        }
        if let Some(error) = log_error.lock().take() {
            if let Err(pipeline_error) = &result {
                return Err(error).with_context(|| {
                    format!(
                        "Writing {} after run failed: {pipeline_error:#}",
                        log_path.display()
                    )
                });
            }
            return Err(error).with_context(|| format!("Writing {}", log_path.display()));
        }
    }
    result
}

fn run(args: &Args) -> Result<()> {
    log::info!("Rustaroo v{}", rustaroo::VERSION);
    log::info!("Mode: {:?}", args.mode);

    // Validate input files
    for input_file in &args.input {
        if !input_file.exists() {
            anyhow::bail!("Input file does not exist: {}", input_file.display());
        }
    }

    std::fs::create_dir_all(&args.out_dir)?;
    let work_dir = if args.minimal {
        Some(
            tempfile::Builder::new()
                .prefix(".rustaroo-")
                .tempdir_in(&args.out_dir)?,
        )
    } else {
        None
    };
    let work_path = work_dir
        .as_ref()
        .map_or(args.out_dir.as_path(), |dir| dir.path());

    // Convert mode to string for compatibility
    let mode_str = match args.mode {
        CleanMode::Strict => "strict",
        CleanMode::Moderate => "moderate",
        CleanMode::Sensitive => "sensitive",
    };

    // Set up rustaroo arguments
    let input_files: Vec<String> = args
        .input
        .iter()
        .map(|p| p.to_string_lossy().to_string())
        .collect();

    let mut rustaroo_args = args::RustarooArgs::new(mode_str.to_string(), input_files);
    rustaroo_args.id = args.threshold;
    rustaroo_args.family_threshold = args.family_threshold;
    rustaroo_args.len_dif_percent = args.len_dif_percent;
    rustaroo_args.min_trailing_support = args.min_trailing_support;
    rustaroo_args.trailing_recursive = args.trailing_recursive;
    rustaroo_args.edge_support_threshold = args.edge_support_threshold;
    rustaroo_args.remove_by_consensus = args.remove_by_consensus;

    // Set default args based on mode
    let rustaroo_args = args::set_default_args(rustaroo_args);

    log::info!("Processing {} input files", rustaroo_args.input_files.len());

    // Main pipeline execution
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build()?;
    pool.install(|| run_rustaroo_pipeline(&rustaroo_args, args, work_path))?;
    if let Some(work_dir) = work_dir {
        let mut names = vec!["pan_genome_reference.fa", "gene_presence_absence.csv"];
        if args.mut_code {
            names.push("mutation_codes.tsv");
        }
        for name in names {
            let destination = args.out_dir.join(name);
            std::fs::rename(work_dir.path().join(name), &destination)
                .with_context(|| format!("Publishing {}", destination.display()))?;
        }
        work_dir
            .close()
            .context("Removing minimal-mode working files")?;
    }

    log::info!("Rustaroo completed successfully!");
    log::info!("Output written to: {}", args.out_dir.display());

    Ok(())
}

fn run_rustaroo_pipeline(
    rustaroo_args: &args::RustarooArgs,
    args: &Args,
    outdir_path: &Path,
) -> Result<()> {
    let pipeline_started = Instant::now();
    let mut timings = Vec::new();
    let outdir = outdir_path.to_string_lossy();

    // Step 1: Process input GFF files
    log::info!("Step 1: Processing input GFF files...");
    let stage_started = Instant::now();
    let all_genes: Vec<usize> = rustaroo_args
        .input_files
        .par_iter()
        .enumerate()
        .map(|(i, input_file)| {
            let proteins =
                prokka::get_gene_list(input_file, i, args.remove_invalid_genes, args.codon_table)?;

            // Write intermediate output files
            let prot_file = outdir_path.join(format!("input_{}.prot.fa", i));
            let dna_file = outdir_path.join(format!("input_{}.dna.fa", i));
            let csv_file = outdir_path.join(format!("input_{}.csv", i));

            if !proteins.is_empty() {
                prokka::output_files(
                    &std::collections::HashMap::new(),
                    &proteins,
                    prot_file.to_str().unwrap(),
                    dna_file.to_str().unwrap(),
                    csv_file.to_str().unwrap(),
                    input_file,
                )?;
            } else {
                anyhow::bail!("No valid coding sequences in {}", input_file);
            }
            Ok(proteins.len())
        })
        .collect::<Result<_>>()?;
    timings.push(("GFF processing", stage_started.elapsed()));
    log::info!(
        "Processed {} genomes, {} genes, {} threads in {:.3}s",
        all_genes.len(),
        all_genes.iter().sum::<usize>(),
        args.threads,
        stage_started.elapsed().as_secs_f64()
    );
    release_freed_memory();

    // Step 2: Run CD-HIT clustering
    log::info!("Step 2: Clustering sequences with CD-HIT...");
    let clustering_started = Instant::now();
    cdhit::check_cdhit_version("cd-hit")?;

    // Combine all protein sequences for clustering while exact-deduplicating
    // into a compact FASTA for CD-HIT (DNA FASTA is only needed starting at
    // Step 5, so its concatenation runs alongside cd-hit below).
    let combined_prot = outdir_path.join("combined_protein_CDS.fasta");
    let dedup_prot = outdir_path.join("cd-hit_dedup_input.fasta");
    let dedup_output = outdir_path.join("cd-hit_dedup_output.fasta");
    let rep_to_dups = combine_and_dedup_proteins(
        outdir_path,
        &combined_prot,
        &dedup_prot,
        all_genes.len(),
    )?;
    release_freed_memory();

    let combined_dna = outdir_path.join("combined_DNA_CDS.fasta");
    let output_file = outdir_path.join("cd-hit_output.fasta");
    let data_file = outdir_path.join("gene_data.csv");

    // Run CD-HIT on deduplicated proteins. Work that neither feeds cd-hit nor
    // depends on its result runs alongside it: assembling combined_DNA_CDS.fasta
    // and gene_data.csv and indexing the annotation IDs as the CSV is written.
    let stage_started = Instant::now();
    let (cdhit_result, early) = std::thread::scope(|scope| {
        let early = scope.spawn(|| {
            prepare_alongside_clustering(outdir_path, &combined_dna, &data_file, all_genes.len())
        });
        let result = cdhit::run_cdhit(
            dedup_prot.to_str().unwrap(),
            dedup_output.to_str().unwrap(),
            rustaroo_args.id.unwrap_or(0.98),
            rustaroo_args.len_dif_percent.unwrap_or(0.98),
            args.threads,
            &outdir,
        );
        (result, early.join())
    });
    let early = early.unwrap_or_else(|panic| std::panic::resume_unwind(panic));
    cdhit_result?;

    let dedup_clstr = outdir_path.join("cd-hit_dedup_output.fasta.clstr");
    let final_clstr = outdir_path.join("cd-hit_output.fasta.clstr");
    expand_dedup_clusters(&dedup_prot, &dedup_clstr, &final_clstr, &rep_to_dups, rustaroo_args.id.unwrap_or(0.98))?;
    drop(rep_to_dups);
    let _ = std::fs::rename(&dedup_output, &output_file);
    let _ = std::fs::remove_file(&dedup_prot);
    let _ = std::fs::remove_file(&dedup_clstr);
    release_freed_memory();
    log::info!(
        "Initial clustering completed in {:.3}s",
        stage_started.elapsed().as_secs_f64()
    );
    timings.push((
        "Initial clustering and input combination",
        clustering_started.elapsed(),
    ));

    // Step 3: Generate initial network
    log::info!("Step 3: Generating pangenome network...");
    let stage_started = Instant::now();
    let cluster_file = outdir_path.join("cd-hit_output.fasta.clstr");

    // gene_data.csv was assembled alongside clustering; its errors surface here,
    // where the assembly used to run.
    let EarlyData {
        gene_data_len,
        annotation_ids,
    } = early?;
    let (annotation_lines, mut annotation_ids) = match annotation_ids {
        Ok((ids, lines)) => (lines, Some(Ok(ids))),
        Err(error) => (0, Some(Err(error))),
    };

    let prot_seq_file = combined_prot.to_str().unwrap();
    let pending = network::PendingNetwork::load(
        cluster_file.to_str().unwrap(),
        data_file.to_str().unwrap(),
        prot_seq_file,
    )?;

    let (nodes, edges) = pending.counts();
    log::info!("Initial network: {} nodes, {} edges", nodes, edges);
    timings.push(("Initial network generation", stage_started.elapsed()));

    // Step 4: Clean network
    log::info!("Step 4: Cleaning network...");

    let stage_started = Instant::now();
    let (mut graph, seqid_to_centroid) = pending.collapse()?;
    timings.push(("Paralog context collapse", stage_started.elapsed()));
    log::info!(
        "Paralog context collapse completed in {:.3}s",
        stage_started.elapsed().as_secs_f64()
    );

    let family_started = Instant::now();
    log::info!("Building DNA similarity index...");
    let stage_started = Instant::now();
    let dna_index = family_index::FamilyIndex::build(
        &graph,
        &outdir,
        0.98,
        args.family_len_dif_percent,
        args.threads,
        true,
    )?;
    timings.push(("DNA similarity index", stage_started.elapsed()));
    let stage_started = Instant::now();
    clean_network::collapse_families_indexed(
        &mut graph,
        &seqid_to_centroid,
        &dna_index,
        &[1, 2, 3],
        args.quiet,
        true,
        args.length_outlier_support_proportion,
    )?;
    drop(dna_index);
    timings.push(("DNA family collapse", stage_started.elapsed()));
    let family_threshold = rustaroo_args.family_threshold.unwrap_or(0.7);
    log::info!("Building protein similarity index...");
    let stage_started = Instant::now();
    let protein_index = family_index::FamilyIndex::build(
        &graph,
        &outdir,
        family_threshold,
        args.family_len_dif_percent,
        args.threads,
        false,
    )?;
    timings.push(("Protein similarity index", stage_started.elapsed()));
    let stage_started = Instant::now();
    clean_network::collapse_families_indexed(
        &mut graph,
        &seqid_to_centroid,
        &protein_index,
        &[1, 2, 3],
        args.quiet,
        false,
        args.length_outlier_support_proportion,
    )?;
    timings.push(("Protein family collapse", stage_started.elapsed()));

    // Trim trailing ends after correcting mistranslations and families.
    let stage_started = Instant::now();
    let min_support = rustaroo_args.min_trailing_support.unwrap_or(3);
    let max_recursive = rustaroo_args.trailing_recursive.unwrap_or(2);
    clean_network::trim_low_support_trailing_ends(&mut graph, min_support, max_recursive)?;
    timings.push(("Trailing-end trimming", stage_started.elapsed()));

    log::info!(
        "Family cleaning completed in {:.3}s",
        family_started.elapsed().as_secs_f64()
    );

    // Compact StableGraph dead slots (90%+ of initial nodes were merged/removed)
    // while preserving exact relative node and edge order and insertion_order.
    if petgraph::visit::NodeIndexable::node_bound(&graph) > graph.node_count().saturating_mul(2) {
        let mut old_to_new = vec![petgraph::graph::NodeIndex::end(); petgraph::visit::NodeIndexable::node_bound(&graph)];
        let edge_ids: Vec<_> = graph.edge_indices().collect();
        let mut edges = Vec::with_capacity(edge_ids.len());
        for e in edge_ids {
            if let Some((a, b)) = graph.edge_endpoints(e) {
                if let Some(w) = graph.remove_edge(e) {
                    edges.push((a, b, w));
                }
            }
        }
        let node_ids: Vec<_> = graph.node_indices().collect();
        let mut compact = network::Graph::with_capacity(node_ids.len(), edges.len());
        for old in node_ids {
            if let Some(w) = graph.remove_node(old) {
                old_to_new[old.index()] = compact.add_node(w);
            }
        }
        drop(graph);
        for (a, b, w) in edges {
            compact.add_edge(old_to_new[a.index()], old_to_new[b.index()], w);
        }
        graph = compact;
        release_freed_memory();
    }

    log::info!(
        "Cleaned network: {} nodes, {} edges",
        graph.node_count(),
        graph.edge_count()
    );

    // Step 5: Find missing genes
    let mut refind_ids = None;
    if args.refind_mode != RefindMode::Off {
        log::info!("Step 5: Finding missing genes...");
        let refind_started = Instant::now();
        let stage_started = Instant::now();
        let dna_file = outdir_path.join("combined_DNA_CDS.fasta");
        let ids = find_missing::find_missing_with_ids(
            &mut graph,
            &rustaroo_args.input_files,
            data_file.to_str().unwrap(),
            dna_file.to_str().unwrap(),
            prot_seq_file,
            &find_missing::RefindOptions {
                search_radius: args.search_radius,
                prop_match: args.refind_prop_match,
                pairwise_id_thresh: rustaroo_args.id.unwrap_or(0.98),
                merge_id_thresh: family_threshold.max(0.8),
                remove_by_consensus: rustaroo_args.remove_by_consensus.unwrap_or(false),
                only_valid_genes: args.refind_mode == RefindMode::Strict,
                creation_order_ties: true,
                verbose: !args.quiet,
            },
            annotation_ids.take(),
        )?;
        // Refinding appended to gene_data.csv; the presence/absence map is
        // this map extended with the appended lines (see below).
        refind_ids = Some(ids);
        timings.push(("Missing-gene refinding", stage_started.elapsed()));
        let stage_started = Instant::now();
        clean_network::collapse_families_indexed(
            &mut graph,
            &seqid_to_centroid,
            &protein_index,
            &[1, 2, 3],
            args.quiet,
            false,
            args.length_outlier_support_proportion,
        )?;
        timings.push(("Post-refinding family collapse", stage_started.elapsed()));
        let stage_started = Instant::now();
        clean_network::clean_misassembly_edges(
            &mut graph,
            rustaroo_args.edge_support_threshold.unwrap_or(0),
        );
        timings.push(("Misassembly edge cleaning", stage_started.elapsed()));
        log::info!(
            "Missing-gene search completed in {:.3}s",
            refind_started.elapsed().as_secs_f64()
        );
    }
    // Neither the centroid map nor the protein similarity index is used after
    // family collapse; release both before alignments and output generation.
    drop(seqid_to_centroid);
    drop(protein_index);
    release_freed_memory();

    // Step 6: Generate alignments
    if !args.skip_core_aln {
        log::info!("Step 6: Generating core gene alignments...");
        let stage_started = Instant::now();
        let core_threshold = 0.99; // 99% of genomes
        alignments::generate_core_gene_alignments(
            &graph,
            &outdir,
            &args.aligner,
            args.threads,
            core_threshold,
            args.quiet,
        )?;
        timings.push(("Core gene alignment", stage_started.elapsed()));
        log::info!(
            "Core alignment completed in {:.3}s",
            stage_started.elapsed().as_secs_f64()
        );
    }

    // Step 7: Generate output files
    log::info!("Step 7: Generating output files...");
    let output_started = Instant::now();
    let stage_started = Instant::now();

    // Create isolate mapping
    let mut mems_to_isolates = std::collections::HashMap::new();
    for (i, input_file) in rustaroo_args.input_files.iter().enumerate() {
        let name = std::path::Path::new(input_file)
            .file_stem()
            .and_then(|s| s.to_str())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("isolate_{}", i));
        mems_to_isolates.insert(i, name);
    }

    let data_path = data_file.to_str().unwrap();
    // Generate presence/absence output first and immediately drop `orig_ids`
    // before preloading reference members so the two maps never overlap in RAM.
    let family_names = {
        // Same as load_annotation_ids on the final gene_data.csv: the map
        // of its initial contents, extended with any lines refinding appended.
        let orig_ids = match refind_ids {
            Some(ids) => {
                find_missing::load_annotation_ids_from(
                    data_path,
                    ids,
                    gene_data_len,
                    annotation_lines,
                )?
                .0
            }
            None => annotation_ids
                .take()
                .expect("annotation IDs are consumed only by refinding")?,
        };

        output::generate_roary_gene_presence_absence(&graph, &mems_to_isolates, &orig_ids, &outdir)?
    };
    release_freed_memory();
    timings.push(("Presence/absence output", stage_started.elapsed()));

    // Generate pan-genome reference (and, alongside it, the graph files,
    // which are independent outputs)
    let reference = || -> Result<std::time::Duration> {
        let stage_started = Instant::now();
        let reference_preload =
            output::preload_reference(&graph, data_path, rustaroo_args.input_files.len());
        output::generate_pan_genome_reference_with(
            reference_preload,
            &graph,
            &rustaroo_args.input_files,
            &family_names,
            &outdir,
            args.mut_code,
        )?;
        Ok(stage_started.elapsed())
    };

    if args.minimal {
        timings.push(("Reference generation", reference()?));
        log::info!("Generated presence/absence matrix and reference");
    } else {
        let graph_files = || -> Result<std::time::Duration> {
            let stage_started = Instant::now();
            let gml_file = outdir_path.join("final_graph.gml");
            let mut isolate_names: Vec<_> = mems_to_isolates.iter().collect();
            isolate_names.sort_by_key(|(member, _)| *member);
            let isolate_names: Vec<&str> = isolate_names
                .iter()
                .map(|(_, name)| name.as_str())
                .collect();
            output::write_gml(&graph, &isolate_names, gml_file.to_str().unwrap())?;
            output::write_summary_stats(&graph, &outdir, all_genes.len())?;
            output::generate_common_struct_presence_absence(
                &graph,
                &family_names,
                &mems_to_isolates,
                &outdir,
                rustaroo_args.min_edge_support_sv.unwrap_or(2),
            )?;
            Ok(stage_started.elapsed())
        };
        let (reference_elapsed, graph_elapsed) = rayon::join(reference, graph_files);
        timings.push(("Reference generation", reference_elapsed?));
        timings.push(("Graph and summary output", graph_elapsed?));
        log::info!("Generated presence/absence matrix, reference, graph, and structural variants");
    }
    log::info!(
        "Output generation completed in {:.3}s",
        output_started.elapsed().as_secs_f64()
    );

    let total = pipeline_started.elapsed();
    let measured: std::time::Duration = timings.iter().map(|(_, elapsed)| *elapsed).sum();
    timings.push(("Other pipeline overhead", total.saturating_sub(measured)));
    log::info!("Timing breakdown (wall time):");
    for (name, elapsed) in timings {
        log::info!(
            "  {:<40} {:>10.3}s ({:>5.1}%)",
            name,
            elapsed.as_secs_f64(),
            100.0 * elapsed.as_secs_f64() / total.as_secs_f64()
        );
    }
    log::info!("Pipeline total: {:.3}s", total.as_secs_f64());

    Ok(())
}

/// Results of the work run alongside the initial cd-hit clustering.
struct EarlyData {
    /// Length of gene_data.csv as first written (before refinding appends).
    gene_data_len: u64,
    /// `load_annotation_ids` of the initial gene_data.csv, with its line count.
    annotation_ids: Result<(find_missing::AnnotationIds, usize)>,
}

/// Assemble combined_DNA_CDS.fasta and gene_data.csv. Index the rows while
/// they are in memory, deferring parse errors to the original consumer.
fn prepare_alongside_clustering(
    outdir_path: &Path,
    combined_dna: &Path,
    data_file: &Path,
    genome_count: usize,
) -> Result<EarlyData> {
    let csv_path = data_file.to_string_lossy();
    let (dna_res, csv_res, ann_res) = std::thread::scope(|scope| {
        let dna_handle = scope.spawn(|| -> Result<()> {
            let mut combined_dna_file = std::io::BufWriter::with_capacity(1024 * 1024, std::fs::File::create(combined_dna)?);
            let mut copy_buf = vec![0u8; 256 * 1024];
            for i in 0..genome_count {
                let dna_file = outdir_path.join(format!("input_{}.dna.fa", i));
                let mut src = std::fs::File::open(dna_file)?;
                loop {
                    let n = std::io::Read::read(&mut src, &mut copy_buf)?;
                    if n == 0 { break; }
                    combined_dna_file.write_all(&copy_buf[..n])?;
                }
            }
            combined_dna_file.flush()?;
            Ok(())
        });

        let csv_handle = scope.spawn(|| -> Result<u64> {
            let mut data_csv =
                std::io::BufWriter::with_capacity(1024 * 1024, std::fs::File::create(data_file)?);
            writeln!(
                data_csv,
                "gff_file,scaffold_name,clustering_id,annotation_id,prot_sequence,dna_sequence,gene_name,description"
            )?;
            let mut buf = Vec::new();
            for i in 0..genome_count {
                let csv_file = outdir_path.join(format!("input_{}.csv", i));
                if let Ok(mut f) = std::fs::File::open(&csv_file) {
                    buf.clear();
                    std::io::Read::read_to_end(&mut f, &mut buf)?;
                    if memchr::memchr(b'\r', &buf).is_some() {
                        let content = std::str::from_utf8(&buf)?;
                        write_csv_body(&mut data_csv, content)?;
                    } else if let Some(header_end) = memchr::memchr(b'\n', &buf) {
                        let body = &buf[header_end + 1..];
                        data_csv.write_all(body)?;
                        if !body.is_empty() && *body.last().unwrap() != b'\n' {
                            data_csv.write_all(b"\n")?;
                        }
                    }
                }
            }
            data_csv.flush()?;
            Ok(data_csv
                .into_inner()
                .map_err(|error| error.into_error())?
                .metadata()?
                .len())
        });

        let per_file: Vec<
            Result<(
                usize,
                Option<find_missing::AnnotationIds>,
                Option<(usize, String)>,
            )>,
        > = (0..genome_count)
            .into_par_iter()
            .map(|i| {
                let csv_file = outdir_path.join(format!("input_{}.csv", i));
                let Ok(bytes) = std::fs::read(&csv_file) else {
                    return Ok((0, None, None));
                };
                let Some(header_end) = memchr::memchr(b'\n', &bytes) else {
                    return Ok((0, None, None));
                };
                let body = &bytes[header_end + 1..];
                let mut ids = find_missing::AnnotationIds::default();
                let mut local_line = 0usize;
                let mut pos = 0usize;
                while pos < body.len() {
                    let nl = memchr::memchr(b'\n', &body[pos..]).map_or(body.len(), |r| pos + r);
                    let mut row = &body[pos..nl];
                    if row.last() == Some(&b'\r') {
                        row = &row[..row.len() - 1];
                    }
                    local_line += 1;
                    let mut iter = memchr::memchr_iter(b',', row);
                    let c1 = iter.next();
                    let c2 = iter.next();
                    let c3 = iter.next();
                    let c4 = iter.next();
                    let id_bytes = c2.map(|s| &row[s + 1..c3.unwrap_or(row.len())]);
                    let ann_bytes = c3.map(|s| &row[s + 1..c4.unwrap_or(row.len())]);
                    match (c1, id_bytes, ann_bytes) {
                        (Some(_), Some(id_b), Some(ann_b))
                            if !id_b.is_empty() && !ann_b.is_empty() =>
                        {
                            let id = std::str::from_utf8(id_b)?;
                            let ann = std::str::from_utf8(ann_b)?;
                            ids.insert(id, ann);
                        }
                        (_, id_b, _) if id_b.map_or(true, |b| b.is_empty()) => {
                            return Ok((
                                local_line,
                                None,
                                Some((local_line, "Missing clustering ID".to_string())),
                            ));
                        }
                        _ => {
                            return Ok((
                                local_line,
                                None,
                                Some((local_line, "Missing annotation ID".to_string())),
                            ));
                        }
                    }
                    pos = if nl < body.len() { nl + 1 } else { body.len() };
                }
                Ok((local_line, Some(ids), None))
            })
            .collect();

        let dna_res = dna_handle
            .join()
            .unwrap_or_else(|p| std::panic::resume_unwind(p));
        let csv_res = csv_handle
            .join()
            .unwrap_or_else(|p| std::panic::resume_unwind(p));
        (dna_res, csv_res, per_file)
    });

    dna_res?;
    let gene_data_len = csv_res?;

    let mut annotation_ids = find_missing::AnnotationIds::default();
    let mut total_lines = 1usize;
    let mut ann_result = Ok(());
    for entry in ann_res {
        match entry {
            Ok((n_lines, Some(shard), None)) => {
                if ann_result.is_ok() {
                    annotation_ids.extend_from(shard);
                    total_lines += n_lines;
                }
            }
            Ok((n_lines, None, None)) => {
                if ann_result.is_ok() {
                    total_lines += n_lines;
                }
            }
            Ok((_, _, Some((err_offset, msg)))) => {
                if ann_result.is_ok() {
                    ann_result = Err(anyhow::anyhow!(
                        "{msg} in {csv_path} at line {}",
                        total_lines + err_offset
                    ));
                }
            }
            Err(e) => {
                if ann_result.is_ok() {
                    ann_result = Err(e);
                }
            }
        }
    }
    let annotation_ids = ann_result.map(|()| (annotation_ids, total_lines));

    Ok(EarlyData {
        gene_data_len,
        annotation_ids,
    })
}

/// Write every line of `content` after the header, each followed by `\n`,
/// exactly as `for line in content.lines().skip(1) { writeln!(out, "{line}") }`.
/// Without any `\r`, that output is the raw text after the first newline
/// (plus a final newline if missing), so it is copied in one write.
fn write_csv_body(out: &mut impl Write, content: &str) -> io::Result<()> {
    if memchr::memchr(b'\r', content.as_bytes()).is_some() {
        for line in content.lines().skip(1) {
            writeln!(out, "{}", line)?;
        }
        return Ok(());
    }
    let Some(header_end) = memchr::memchr(b'\n', content.as_bytes()) else {
        return Ok(());
    };
    let body = &content[header_end + 1..];
    out.write_all(body.as_bytes())?;
    if !body.is_empty() && !body.ends_with('\n') {
        out.write_all(b"\n")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{find_missing, prepare_alongside_clustering, write_csv_body};
    use std::io::Write;

    #[test]
    fn combined_csv_index_matches_reload_and_defers_errors() -> anyhow::Result<()> {
        let dir = tempfile::tempdir()?;
        let root = dir.path();
        let dna = root.join("combined.fa");
        let csv = root.join("gene_data.csv");
        let path = csv.to_str().unwrap();
        for (i, body) in ["a,s,0_0_0,first\r\n", "b,s,1_0_0,second\nb,s,0_0_0,last"]
            .iter()
            .enumerate()
        {
            std::fs::write(root.join(format!("input_{i}.dna.fa")), "")?;
            std::fs::write(
                root.join(format!("input_{i}.csv")),
                format!("header\n{body}"),
            )?;
        }
        let prepared = prepare_alongside_clustering(root, &dna, &csv, 2)?;
        assert_eq!(prepared.gene_data_len, std::fs::metadata(&csv)?.len());
        assert_eq!(
            prepared.annotation_ids?,
            find_missing::load_annotation_ids_from(path, Default::default(), 0, 0)?
        );
        std::fs::write(root.join("input_0.csv"), "header\na,s,,missing\n")?;
        let prepared = prepare_alongside_clustering(root, &dna, &csv, 2)?;
        assert!(std::fs::read_to_string(&csv)?.ends_with("b,s,0_0_0,last\n"));
        assert_eq!(
            prepared.annotation_ids.unwrap_err().to_string(),
            find_missing::load_annotation_ids(path)
                .unwrap_err()
                .to_string()
        );
        Ok(())
    }

    #[test]
    fn csv_body_copy_matches_line_loop() {
        for content in [
            "",
            "h",
            "h\n",
            "h\n\n",
            "h\na",
            "h\na\n",
            "h\na\nb",
            "h\na\n\nb\n\n",
            "h\r\na\r\n",
            "h\na\rb\n",
            "h\na\r",
            "\n\n\n",
            "\na",
        ] {
            let mut expected = Vec::new();
            for (j, line) in content.lines().enumerate() {
                if j > 0 {
                    writeln!(expected, "{}", line).unwrap();
                }
            }
            let mut actual = Vec::new();
            write_csv_body(&mut actual, content).unwrap();
            assert_eq!(actual, expected, "{content:?}");
        }
    }
}

enum DupMemberId {
    Packed(u32, u32, u32),
    Other(String),
}

struct DupEntry {
    pos: u32,
    id: DupMemberId,
}

struct DedupState {
    /// For each unique sequence ID (string header), its input position, length,
    /// and all subsequent exact duplicates in strictly increasing input order.
    by_rep: std::collections::HashMap<String, (u32, u32, Vec<DupEntry>)>,
    /// Input position and sequence length for every unique sequence (including reps without dups).
    unique_meta: std::collections::HashMap<String, (u32, u32)>,
}

#[inline]
fn parse_packed_id(s: &str) -> Option<(u32, u32, u32)> {
    let mut parts = s.split('_');
    let a = parts.next()?;
    let b = parts.next()?;
    let c = parts.next()?;
    if parts.next().is_some() {
        return None;
    }
    let parse_part = |p: &str| -> Option<u32> {
        let bytes = p.as_bytes();
        if bytes.is_empty() || (bytes.len() > 1 && bytes[0] == b'0') {
            return None;
        }
        let mut v = 0u32;
        for &ch in bytes {
            if !ch.is_ascii_digit() {
                return None;
            }
            v = v.checked_mul(10)?.checked_add((ch - b'0') as u32)?;
        }
        Some(v)
    };
    Some((parse_part(a)?, parse_part(b)?, parse_part(c)?))
}

#[inline]
fn hash_bytes_64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut chunks = bytes.chunks_exact(8);
    for c in chunks.by_ref() {
        let w = u64::from_le_bytes(c.try_into().unwrap());
        h = (h ^ w).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        h = h.rotate_left(27);
    }
    for &b in chunks.remainder() {
        h = (h ^ u64::from(b)).wrapping_mul(0x1000_0000_01b3);
    }
    h ^ (h >> 33)
}

fn combine_and_dedup_proteins(
    outdir_path: &Path,
    combined_prot: &Path,
    dedup_prot: &Path,
    genome_count: usize,
) -> Result<DedupState> {
    let started = Instant::now();
    let mut combined_file =
        std::io::BufWriter::with_capacity(1024 * 1024, std::fs::File::create(combined_prot)?);
    let mut dedup_file =
        std::io::BufWriter::with_capacity(1024 * 1024, std::fs::File::create(dedup_prot)?);

    let mut seq_arena: Vec<u8> = Vec::with_capacity(64 * 1024 * 1024);
    let mut seq_spans: Vec<(u64, u32)> = Vec::new();
    let mut rep_ids: Vec<String> = Vec::new();
    let mut rep_pos: Vec<u32> = Vec::new();
    let mut buckets: std::collections::HashMap<u64, Vec<u32>> = std::collections::HashMap::new();
    let mut dups_by_rep: std::collections::HashMap<u32, Vec<DupEntry>> =
        std::collections::HashMap::new();

    let mut raw_buf: Vec<u8> = Vec::with_capacity(2 * 1024 * 1024);
    let mut cur_id = String::new();
    let mut cur_seq: Vec<u8> = Vec::with_capacity(2048);
    let mut total_seqs: u32 = 0;

    let mut flush_record = |id: &mut String,
                            seq: &mut Vec<u8>,
                            dedup_file: &mut std::io::BufWriter<std::fs::File>,
                            seq_arena: &mut Vec<u8>,
                            seq_spans: &mut Vec<(u64, u32)>,
                            rep_ids: &mut Vec<String>,
                            rep_pos: &mut Vec<u32>,
                            buckets: &mut std::collections::HashMap<u64, Vec<u32>>,
                            dups_by_rep: &mut std::collections::HashMap<u32, Vec<DupEntry>>,
                            total_seqs: &mut u32|
     -> Result<()> {
        if id.is_empty() {
            seq.clear();
            return Ok(());
        }
        let pos = *total_seqs;
        *total_seqs += 1;
        let h = hash_bytes_64(seq);
        let entry = buckets.entry(h).or_default();
        let mut matched: Option<u32> = None;
        for &uid in entry.iter() {
            let (off, len) = seq_spans[uid as usize];
            if len as usize == seq.len() {
                let s = off as usize;
                if &seq_arena[s..s + len as usize] == seq.as_slice() {
                    matched = Some(uid);
                    break;
                }
            }
        }
        if let Some(uid) = matched {
            let member = match parse_packed_id(id) {
                Some((a, b, c)) => DupMemberId::Packed(a, b, c),
                None => DupMemberId::Other(id.clone()),
            };
            dups_by_rep
                .entry(uid)
                .or_default()
                .push(DupEntry { pos, id: member });
        } else {
            let uid = rep_ids.len() as u32;
            let off = seq_arena.len() as u64;
            seq_arena.extend_from_slice(seq);
            seq_spans.push((off, seq.len() as u32));
            rep_ids.push(id.clone());
            rep_pos.push(pos);
            entry.push(uid);
            dedup_file.write_all(b">")?;
            dedup_file.write_all(id.as_bytes())?;
            dedup_file.write_all(b"\n")?;
            dedup_file.write_all(seq)?;
            dedup_file.write_all(b"\n")?;
        }
        id.clear();
        seq.clear();
        Ok(())
    };

    for i in 0..genome_count {
        let prot_file = outdir_path.join(format!("input_{}.prot.fa", i));
        raw_buf.clear();
        std::io::Read::read_to_end(&mut std::fs::File::open(prot_file)?, &mut raw_buf)?;
        combined_file.write_all(&raw_buf)?;

        let mut pos = 0usize;
        while pos < raw_buf.len() {
            let nl = memchr::memchr(b'\n', &raw_buf[pos..]).map_or(raw_buf.len(), |r| pos + r);
            let mut line = &raw_buf[pos..nl];
            if line.last() == Some(&b'\r') {
                line = &line[..line.len() - 1];
            }
            pos = if nl < raw_buf.len() { nl + 1 } else { nl };
            if line.is_empty() {
                continue;
            }
            if line[0] == b'>' {
                flush_record(
                    &mut cur_id,
                    &mut cur_seq,
                    &mut dedup_file,
                    &mut seq_arena,
                    &mut seq_spans,
                    &mut rep_ids,
                    &mut rep_pos,
                    &mut buckets,
                    &mut dups_by_rep,
                    &mut total_seqs,
                )?;
                let rest = &line[1..];
                let end = rest
                    .iter()
                    .position(|b| b.is_ascii_whitespace())
                    .unwrap_or(rest.len());
                cur_id.push_str(std::str::from_utf8(&rest[..end])?);
            } else {
                cur_seq.extend_from_slice(line);
            }
        }
        flush_record(
            &mut cur_id,
            &mut cur_seq,
            &mut dedup_file,
            &mut seq_arena,
            &mut seq_spans,
            &mut rep_ids,
            &mut rep_pos,
            &mut buckets,
            &mut dups_by_rep,
            &mut total_seqs,
        )?;
    }
    combined_file.flush()?;
    dedup_file.flush()?;

    let unique_count = rep_ids.len();
    drop(seq_arena);
    drop(buckets);

    let mut unique_meta = std::collections::HashMap::with_capacity(unique_count);
    let mut by_rep = std::collections::HashMap::with_capacity(dups_by_rep.len());
    for (uid, id) in rep_ids.into_iter().enumerate() {
        let p = rep_pos[uid];
        let l = seq_spans[uid].1;
        if let Some(members) = dups_by_rep.remove(&(uid as u32)) {
            by_rep.insert(id.clone(), (p, l, members));
        }
        unique_meta.insert(id, (p, l));
    }
    drop(seq_spans);
    drop(rep_pos);

    log::info!(
        "Protein exact dedup: {} total -> {} unique ({:.2}x reduction) in {:.3}s",
        total_seqs,
        unique_count,
        if unique_count > 0 {
            total_seqs as f64 / unique_count as f64
        } else {
            1.0
        },
        started.elapsed().as_secs_f64()
    );
    Ok(DedupState {
        by_rep,
        unique_meta,
    })
}

/// Expand deduplicated CD-HIT .clstr back to all input sequences while
/// preserving exact CD-HIT -g 1 assignment for duplicates of non-representative
/// sequences when a same-length cluster representative appeared between the
/// first occurrence and the duplicate.
fn expand_dedup_clusters(
    dedup_prot: &Path,
    dedup_clstr: &Path,
    final_clstr: &Path,
    state: &DedupState,
    id_threshold: f64,
) -> Result<()> {
    let started = Instant::now();
    // Pass 1: parse dedup_clstr into clusters: (header_line, rep_id, raw_lines, non_rep_members_with_pct)
    struct ParsedCluster {
        header: String,
        rep_id: String,
        lines: Vec<String>,
        members: Vec<(String, f64, bool)>, // (seq_id, pct, is_rep)
    }
    let mut clusters: Vec<ParsedCluster> = Vec::new();
    let mut reps_by_len: std::collections::HashMap<u32, Vec<(u32, usize, String)>> =
        std::collections::HashMap::new();

    {
        let mut reader =
            std::io::BufReader::with_capacity(1024 * 1024, std::fs::File::open(dedup_clstr)?);
        let mut line = String::new();
        while std::io::BufRead::read_line(&mut reader, &mut line)? > 0 {
            if line.starts_with('>') {
                clusters.push(ParsedCluster {
                    header: line.clone(),
                    rep_id: String::new(),
                    lines: Vec::new(),
                    members: Vec::new(),
                });
            } else if !clusters.is_empty() {
                let cid = clusters.len() - 1;
                let cl = &mut clusters[cid];
                cl.lines.push(line.clone());
                if let Some(gt) = memchr::memchr(b'>', line.as_bytes()) {
                    let after = &line[gt + 1..];
                    let seq_id = match memchr::memmem::find(after.as_bytes(), b"...") {
                        Some(end) => &after[..end],
                        None => after.trim_end(),
                    };
                    let is_rep = line.trim_end().ends_with('*');
                    let pct = if is_rep {
                        100.0
                    } else if let Some(at) = line.rfind("at ") {
                        let s = &line[at + 3..];
                        let end = s.find('%').unwrap_or(s.len());
                        s[..end].trim().parse::<f64>().unwrap_or(0.0)
                    } else {
                        0.0
                    };
                    if is_rep {
                        cl.rep_id = seq_id.to_string();
                        if let Some(&(rpos, rlen)) = state.unique_meta.get(seq_id) {
                            reps_by_len
                                .entry(rlen)
                                .or_default()
                                .push((rpos, cid, seq_id.to_string()));
                        }
                    }
                    cl.members.push((seq_id.to_string(), pct, is_rep));
                }
            }
            line.clear();
        }
    }
    for list in reps_by_len.values_mut() {
        list.sort_unstable_by_key(|&(pos, _, _)| pos);
    }

    // Identify non-rep unique sequences with duplicates that have at least one
    // same-length representative appearing between first_pos and max_dup_pos.
    let mut needed_ids: std::collections::HashSet<&str> = std::collections::HashSet::new();
    struct CandidateCheck<'a> {
        orig_cid: usize,
        seq_id: &'a str,
        orig_pct: f64,
        first_pos: u32,
        seq_len: u32,
        dups: &'a [DupEntry],
        rep_lo: usize,
        rep_hi: usize,
    }
    let mut checks: Vec<CandidateCheck<'_>> = Vec::new();
    let mut extra_members: Vec<Vec<&DupMemberId>> = vec![Vec::new(); clusters.len()];

    for (cid, cl) in clusters.iter().enumerate() {
        for (seq_id, pct, is_rep) in &cl.members {
            let Some((first_pos, seq_len, dups)) = state.by_rep.get(seq_id.as_str()) else {
                continue;
            };
            if *is_rep || dups.is_empty() {
                for d in dups {
                    extra_members[cid].push(&d.id);
                }
                continue;
            }
            let max_dup_pos = dups.last().unwrap().pos;
            let (rep_lo, rep_hi) = if let Some(rlist) = reps_by_len.get(seq_len) {
                let lo = rlist.partition_point(|&(p, _, _)| p <= *first_pos);
                let hi = rlist.partition_point(|&(p, _, _)| p < max_dup_pos);
                (lo, hi)
            } else {
                (0, 0)
            };
            if rep_lo >= rep_hi {
                for d in dups {
                    extra_members[cid].push(&d.id);
                }
            } else {
                needed_ids.insert(seq_id.as_str());
                let rlist = &reps_by_len[seq_len];
                for (_, _, rid) in &rlist[rep_lo..rep_hi] {
                    needed_ids.insert(rid.as_str());
                }
                checks.push(CandidateCheck {
                    orig_cid: cid,
                    seq_id: seq_id.as_str(),
                    orig_pct: *pct,
                    first_pos: *first_pos,
                    seq_len: *seq_len,
                    dups: dups.as_slice(),
                    rep_lo,
                    rep_hi,
                });
            }
        }
    }

    // Stream dedup_prot once to load only the needed sequences (~few MB).
    let mut needed_seqs: std::collections::HashMap<String, Vec<u8>> =
        std::collections::HashMap::with_capacity(needed_ids.len());
    if !needed_ids.is_empty() {
        let mut reader =
            std::io::BufReader::with_capacity(1024 * 1024, std::fs::File::open(dedup_prot)?);
        let mut line = String::new();
        let mut cur_wanted: Option<String> = None;
        let mut cur_buf: Vec<u8> = Vec::new();
        while std::io::BufRead::read_line(&mut reader, &mut line)? > 0 {
            let trimmed = line.trim_end_matches(&['\r', '\n'][..]);
            if let Some(rest) = trimmed.strip_prefix('>') {
                if let Some(prev) = cur_wanted.take() {
                    needed_seqs.insert(prev, std::mem::take(&mut cur_buf));
                }
                let id = rest.split_whitespace().next().unwrap_or("");
                if needed_ids.contains(id) {
                    cur_wanted = Some(id.to_string());
                    cur_buf.clear();
                }
            } else if cur_wanted.is_some() {
                cur_buf.extend_from_slice(trimmed.as_bytes());
            }
            line.clear();
        }
        if let Some(prev) = cur_wanted.take() {
            needed_seqs.insert(prev, cur_buf);
        }
    }

    // Resolve each candidate check against same-length reps in (first_pos, max_dup_pos).
    let mut reassigned: usize = 0;
    for chk in checks {
        let Some(u_seq) = needed_seqs.get(chk.seq_id) else {
            for d in chk.dups {
                extra_members[chk.orig_cid].push(&d.id);
            }
            continue;
        };
        let u_len = chk.seq_len as usize;
        let orig_matches = ((chk.orig_pct * u_len as f64) / 100.0).round() as usize;
        let min_matches = (id_threshold * u_len as f64).ceil() as usize;
        let rlist = &reps_by_len[&chk.seq_len];
        let mut better: Vec<(u32, usize, usize)> = Vec::new(); // (rpos, rcid, matches)
        for &(rpos, rcid, ref rid) in &rlist[chk.rep_lo..chk.rep_hi] {
            if rcid == chk.orig_cid {
                continue;
            }
            if let Some(r_seq) = needed_seqs.get(rid.as_str()) {
                let mut matches = 0usize;
                for (&a, &b) in u_seq.iter().zip(r_seq.iter()) {
                    if a == b {
                        matches += 1;
                    }
                }
                let orig_rep_len = state
                    .unique_meta
                    .get(clusters[chk.orig_cid].rep_id.as_str())
                    .map_or(chk.seq_len, |&(_, l)| l);
                if matches >= min_matches
                    && (matches > orig_matches
                        || (matches == orig_matches && orig_rep_len > chk.seq_len))
                {
                    better.push((rpos, rcid, matches));
                }
            }
        }
        if better.is_empty() {
            for d in chk.dups {
                extra_members[chk.orig_cid].push(&d.id);
            }
        } else {
            let orig_longer = state
                .unique_meta
                .get(clusters[chk.orig_cid].rep_id.as_str())
                .map_or(false, |&(_, l)| l > chk.seq_len);
            for d in chk.dups {
                let mut best_cid = chk.orig_cid;
                let mut best_m = orig_matches;
                let mut best_is_same_len = !orig_longer;
                for &(rpos, rcid, m) in &better {
                    if rpos < d.pos
                        && (m > best_m || (m == best_m && !best_is_same_len))
                    {
                        best_m = m;
                        best_cid = rcid;
                        best_is_same_len = true;
                    }
                }
                if best_cid != chk.orig_cid {
                    reassigned += 1;
                }
                extra_members[best_cid].push(&d.id);
            }
        }
    }

    // Write final_clstr
    let mut writer =
        std::io::BufWriter::with_capacity(1024 * 1024, std::fs::File::create(final_clstr)?);
    for (cid, cl) in clusters.iter().enumerate() {
        writer.write_all(cl.header.as_bytes())?;
        for l in &cl.lines {
            writer.write_all(l.as_bytes())?;
        }
        for dup in &extra_members[cid] {
            match dup {
                DupMemberId::Packed(a, b, c) => {
                    writeln!(writer, "0\t0aa, >{}_{}_{}... at 100.00%", a, b, c)?;
                }
                DupMemberId::Other(s) => {
                    writeln!(writer, "0\t0aa, >{}... at 100.00%", s)?;
                }
            }
        }
    }
    writer.flush()?;
    log::info!(
        "Expanded deduplicated clusters ({} exact-length reassignments) in {:.3}s",
        reassigned,
        started.elapsed().as_secs_f64()
    );
    Ok(())
}
