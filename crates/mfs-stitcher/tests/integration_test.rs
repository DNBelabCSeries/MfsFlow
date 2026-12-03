use rust_htslib::bam::header::Header;
use rust_htslib::bam::record::{Aux, Cigar, CigarString};
use rust_htslib::bam::{self, Read};
use std::fs::File;
use std::io::Write;

use mfs_stitcher::pipeline::{run_pipeline, PipelineConfig};

#[path = "integration_test/edge_cases.rs"]
mod edge_cases;
#[path = "integration_test/paired_end.rs"]
mod paired_end;
#[path = "integration_test/stitching.rs"]
mod stitching;
