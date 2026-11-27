//! `kira-pairs process`: the fused pipeline.

use std::io::Write;
use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use clap::Args;

use crate::binning::Binner;
use crate::chroms::ChromSizes;
use crate::cli::bin::{resolve_paths, write_bins, write_table};
use crate::cli::common::{Context, Resources, append_pg, new_dict, stdio_path};
use crate::cli::dedup::{DedupDestinations, DedupOutputs};
use crate::cli::output::OutputPlan;
use crate::cli::parse::ParseOpts;
use crate::cli::{BinFormatArg, ClusteringArg, MethodArg, ResourceOpts};
use crate::dedup::{Clustering, DedupConfig, Deduper, Method};
use crate::error::{KiraError, Result};
use crate::metrics::Metrics;
use crate::parse::{HicParser, open_alignments};
use crate::pipeline::{bin_config, consume_sorted_with_deduper, parse_and_sort};
use crate::sort::external::SortConfig;
use crate::stats::{DistBins, StatsAccumulator, StatsFormat};

/// Arguments for `process`.
#[derive(Debug, Args)]
pub struct ProcessArgs {
    /// Input SAM or BAM (name-grouped); `-`/omitted = stdin.
    pub input: Option<PathBuf>,
    /// Output deduplicated .pairs file (omit to skip).
    #[arg(long, value_name = "FILE")]
    pub output_pairs: Option<PathBuf>,
    /// Output duplicates (may equal --output-pairs).
    #[arg(long, value_name = "FILE")]
    pub output_dups: Option<PathBuf>,
    /// Output pairs with an unmapped side (may equal --output-pairs).
    #[arg(long, value_name = "FILE")]
    pub output_unmapped: Option<PathBuf>,
    /// Output statistics (TSV, or YAML/JSON with --yaml/--json).
    #[arg(long, value_name = "FILE")]
    pub output_stats: Option<PathBuf>,
    /// Statistics as YAML.
    #[arg(long)]
    pub yaml: bool,
    /// Statistics as JSON.
    #[arg(long, conflicts_with = "yaml")]
    pub json: bool,
    /// Output binned contacts; one path per --resolution or a path with `{res}`.
    #[arg(long, value_name = "FILE")]
    pub output_bins: Vec<PathBuf>,
    /// Bin table output(s) (`chrom start end`).
    #[arg(long, value_name = "FILE")]
    pub output_bin_table: Vec<PathBuf>,
    /// Bin resolution(s) in bp.
    #[arg(short = 'r', long, value_name = "N")]
    pub resolution: Vec<u64>,
    /// Bin output format.
    #[arg(long, value_enum, default_value_t = BinFormatArg::Coo)]
    pub bin_format: BinFormatArg,
    /// Maximal mismatch for duplicates.
    #[arg(long, default_value_t = 3, value_name = "N")]
    pub max_mismatch: u64,
    /// Duplicate metric.
    #[arg(long, value_enum, default_value_t = MethodArg::Max)]
    pub method: MethodArg,
    /// Duplicate clustering.
    #[arg(long, value_enum, default_value_t = ClusteringArg::Transitive)]
    pub clustering: ClusteringArg,
    /// Keep the original pair_type of duplicates instead of `DD`.
    #[arg(long)]
    pub no_mark_dups: bool,
    /// Add parent_readID to duplicates.
    #[arg(long)]
    pub keep_parent_id: bool,
    /// Parse options.
    #[command(flatten)]
    pub parse: ParseOpts,
    /// Resource options.
    #[command(flatten)]
    pub res: ResourceOpts,
}

/// Run `process`.
pub fn run(a: ProcessArgs, ctx: &Context) -> Result<()> {
    let res = Resources::from_opts(&a.res)?;
    let mut metrics = Metrics::start();
    let mut plan = OutputPlan::default();
    let main = a
        .output_pairs
        .as_ref()
        .map(|_| plan.add("--output-pairs", stdio_path(&a.output_pairs), &[]))
        .transpose()?;
    let mut share: Vec<_> = main.into_iter().collect();
    let dups = a
        .output_dups
        .as_ref()
        .map(|_| plan.add("--output-dups", stdio_path(&a.output_dups), &share))
        .transpose()?;
    share.extend(dups);
    let unmapped = a
        .output_unmapped
        .as_ref()
        .map(|_| plan.add("--output-unmapped", stdio_path(&a.output_unmapped), &share))
        .transpose()?;
    let destinations = DedupDestinations {
        main,
        dups,
        unmapped,
    };
    let stat_id = a
        .output_stats
        .as_ref()
        .map(|_| plan.add("--output-stats", stdio_path(&a.output_stats), &[]))
        .transpose()?;
    if a.output_bins.is_empty() && !a.output_bin_table.is_empty() {
        return Err(KiraError::arg("--output-bin-table requires --output-bins"));
    }
    if !a.output_bins.is_empty() && (a.resolution.is_empty() || a.resolution.contains(&0)) {
        return Err(KiraError::arg(
            "--output-bins requires positive --resolution values",
        ));
    }
    let mut register_bins = |paths: &[PathBuf], label| {
        if paths.is_empty() {
            return Ok(Vec::new());
        }
        resolve_paths(paths, &a.resolution, label)?
            .iter()
            .map(|p| plan.add(label, p.as_deref(), &[]))
            .collect::<Result<Vec<_>>>()
    };
    let output_ids = register_bins(&a.output_bins, "--output-bins")?;
    let bin_ids = register_bins(&a.output_bin_table, "--output-bin-table")?;
    if share.is_empty() && unmapped.is_none() && stat_id.is_none() && output_ids.is_empty() {
        return Err(KiraError::arg("nothing to do: specify at least one output"));
    }
    plan.prepare()?;
    if a.parse.no_flip {
        log::warn!(
            "--no-flip: pairs are not upper-triangular, duplicate detection may be incomplete"
        );
    }
    let chroms = ChromSizes::from_path(&a.parse.chroms_path)?;
    let cfg = a.parse.to_config();
    let (source, sam_header, name) = open_alignments(stdio_path(&a.input), res.io_threads)?;
    let dict = new_dict();
    let mut parser = HicParser::new(cfg, sam_header, &chroms, Arc::clone(&dict))?;
    append_pg(parser.header_mut(), "process", ctx)?;
    let mut header = parser.header().clone();
    header.mark_sorted()?;
    let cols = crate::pairs::columns::ColumnMap::from_names(header.columns())?;
    // Sorter configuration.
    let mut sort_cfg = SortConfig::new(res.threads, res.budget);
    sort_cfg.tmpdir = res.tmpdir.clone();
    sort_cfg.input_name = name.clone();
    let t0 = Instant::now();
    let (mut stream, mut pm) = parse_and_sort(source, &mut parser, &name, sort_cfg, None)?;
    // Outputs.
    let mark_dups = !a.no_mark_dups;
    let (main, dups, unmapped) =
        destinations.open(&plan, &res, &header, a.keep_parent_id, "both")?;
    let stats = a.output_stats.as_ref().map(|_| {
        StatsAccumulator::new(DistBins::default(), dict.get(crate::chroms::UNMAPPED_CHROM))
    });
    let mut outputs = DedupOutputs {
        main,
        dups,
        unmapped,
        mark_dups,
        keep_parent_id: a.keep_parent_id,
        parent_only_on_dups: a.clustering == ClusteringArg::Greedy,
        readid_col: cols.readid,
        pair_type_col: cols.pair_type,
        stats,
        scratch: Vec::with_capacity(256),
    };
    let mut binner = if a.output_bins.is_empty() {
        None
    } else {
        let bcfg = bin_config(
            a.resolution.clone(),
            &chroms,
            res.budget.records / 4,
            res.tmpdir.as_deref(),
        );
        Some(Binner::new(bcfg, Arc::clone(&dict))?)
    };
    let dedup_cfg = DedupConfig {
        max_mismatch: a.max_mismatch,
        method: match a.method {
            MethodArg::Max => Method::Max,
            MethodArg::Sum => Method::Sum,
        },
        clustering: match a.clustering {
            ClusteringArg::Transitive => Clustering::Transitive,
            ClusteringArg::Greedy => Clustering::Greedy,
        },
        keep_parent_id: a.keep_parent_id,
        extra_col_pairs: Vec::new(),
        readid_col: cols.readid,
        input_name: name.clone(),
    };
    let t1 = Instant::now();
    let dm = consume_sorted_with_deduper(
        &mut stream,
        Deduper::new(dedup_cfg, &dict).with_memory_limit(res.budget.records / 4),
        |e| outputs.handle(e),
        binner.as_mut(),
    )?;
    drop(stream);
    let stats = outputs.finish()?;
    if let (Some(id), Some(s)) = (stat_id, stats) {
        let fmt = if a.yaml {
            StatsFormat::Yaml
        } else if a.json {
            StatsFormat::Json
        } else {
            StatsFormat::Tsv
        };
        let text = crate::stats::format::render(&s.snapshot(&dict), fmt);
        let mut w = crate::io::compression::open_output(plan.path(id), res.output_options())?;
        w.write_all(text.as_bytes())?;
        w.finish()?;
    }
    if let Some(b) = binner {
        let (tables, _bm) = b.finish()?;
        for (i, (layout, mut table)) in tables.into_iter().enumerate() {
            write_table(
                &mut table,
                &layout,
                &chroms,
                a.bin_format,
                plan.path(output_ids[i]),
                &res,
            )?;
            if let Some(&id) = bin_ids.get(i) {
                write_bins(&layout, &chroms, plan.path(id), &res)?;
            }
        }
    }
    plan.publish()?;
    pm.dedup_seconds = t1.elapsed().as_secs_f64();
    pm.duplicates = dm.duplicates;
    if ctx.metrics {
        metrics.set("alignments_read", pm.alignments_read);
        metrics.set("records_read", pm.pairs_parsed);
        metrics.set("duplicates", pm.duplicates);
        metrics.set("dedup_peak_state_bytes", dm.peak_state_bytes);
        metrics.set_f("parse_seconds", pm.parse_seconds);
        metrics.set_f("sort_run_seconds", pm.sort.run_seconds);
        metrics.set("number_of_runs", pm.sort.runs);
        metrics.set("temporary_bytes_written", pm.sort.temp_bytes);
        metrics.set("peak_records_buffered", pm.sort.peak_records_buffered);
        metrics.set_f("merge_dedup_seconds", pm.dedup_seconds);
        metrics.set_f("total_seconds", t0.elapsed().as_secs_f64());
        metrics.finalize();
        metrics.print();
    }
    Ok(())
}
