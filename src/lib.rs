//! Rustaroo: a Rust pipeline for pangenome investigation.

pub const VERSION: &str = env!("CARGO_PKG_VERSION");

pub mod abundance_plots;
pub mod alignment;
pub mod alignments;
pub mod args;
pub mod biocode_convert;
pub mod cdhit;
pub mod cdhit_iterative;
pub mod clean_network;
pub mod estimate_fmg;
pub mod estimate_img;
pub mod extract_gene;
pub mod family_index;
pub mod filter_pa;
pub mod find_missing;
pub mod integrate;
pub(crate) mod line_reader;
pub mod merge_graphs;
pub mod merge_nodes;
mod mutcode;
pub mod neighborhood;
pub mod network;
pub mod output;
pub mod post_run_gff;
pub mod post_run_msa;
pub mod prodigal;
pub mod prokka;
pub mod qc_plots;
pub mod reference;
pub mod run_prokka;
pub mod single_linkage;
pub mod spydrpick;
pub mod summary_plots;
pub mod validation;

// Re-exports for convenience
pub use args::set_default_args;
pub use validation::{is_valid_file, is_valid_folder, is_valid_gene};

/// Return freed heap arena pages to the OS on glibc Linux targets after large
/// transient stages so peak RSS does not carry stale arena fragmentation.
pub fn release_freed_memory() {
    // Ensure libmimalloc-sys is linked even in lib tests, and purge mimalloc
    // segments back to the OS (the CLI uses MiMalloc as global allocator).
    let _ = std::hint::black_box(mimalloc::MiMalloc);
    unsafe {
        extern "C" {
            fn mi_collect(force: bool);
        }
        mi_collect(true);
    }
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        extern "C" {
            fn malloc_trim(pad: usize) -> std::ffi::c_int;
        }
        malloc_trim(0);
    }
}
