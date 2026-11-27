//! `kira-pairs dedup`.

use std::path::PathBuf;
use std::sync::Arc;
use std::time::Instant;

use clap::Args;

use crate::cli::common::{Context, Resources, append_pg, new_dict, stdio_path};
use crate::cli::output::OutputPlan;
use crate::cli::{BackendArg, ClusteringArg, MethodArg, ResourceOpts};
use crate::dedup::{Clustering, DedupConfig, Deduper, Emitted, Method, Outcome, mark_pairsam_dup};
use crate::error::{KiraError, Result};
use crate::metrics::{Metrics, Progress};
use crate::pairs::parallel::OrderedParser;
use crate::pairs::reader::PairsReader;
use crate::pairs::writer::PairsWriter;
use crate::stats::{DistBins, StatsAccumulator, StatsFormat};

/// Arguments for `dedup`.
#[derive(Debug, Args)]
pub struct DedupArgs {
    /// Input sorted, upper-triangular .pairs file; `-` or omitted = stdin.
    pub input: Option<PathBuf>,
    /// Output file for deduplicated pairs; `-` or omitted = stdout.
    #[arg(short, long, value_name = "FILE")]
    pub output: Option<PathBuf>,
    /// Output file for duplicates. Same path as --output (or `-`) writes
    /// them together with deduplicated pairs. By default duplicates are dropped.
    #[arg(long, value_name = "FILE")]
    pub output_dups: Option<PathBuf>,
    /// Output file for pairs with an unmapped side (may equal --output or
    /// --output-dups). By default unmapped pairs are dropped.
    #[arg(long, value_name = "FILE")]
    pub output_unmapped: Option<PathBuf>,
    /// Output file for statistics.
    #[arg(long, value_name = "FILE")]
    pub output_stats: Option<PathBuf>,
    /// Write statistics as YAML instead of TSV.
    #[arg(long)]
    pub yaml: bool,
    /// Write statistics as JSON (kira-pairs extension).
    #[arg(long, conflicts_with = "yaml")]
    pub json: bool,
    /// Distance bins per decade for the stats distance histogram.
    #[arg(long, default_value_t = 8, value_name = "N")]
    pub n_dist_bins_decade: usize,
    /// Shared clustering options.
    #[command(flatten)]
    pub dedup: DedupOpts,
    /// Mark duplicates as `DD` in pair_type.
    #[arg(long, default_value_t = true, overrides_with = "no_mark_dups")]
    pub mark_dups: bool,
    /// Keep the original pair_type of duplicates.
    #[arg(long)]
    pub no_mark_dups: bool,
    /// Which outputs receive the header.
    #[arg(long, default_value = "both", value_parser = ["dups", "dedup", "both", "none"])]
    pub send_header_to: String,
    /// Resource options.
    #[command(flatten)]
    pub res: ResourceOpts,
}

/// Clustering options shared by `dedup` and `process`.
#[derive(Debug, Args)]
pub struct DedupOpts {
    /// Pairs with both sides within this distance (bp) are duplicates.
    #[arg(long, default_value_t = 3, value_name = "N")]
    pub max_mismatch: u64,
    /// Distance metric.
    #[arg(long, value_enum, default_value_t = MethodArg::Max)]
    pub method: MethodArg,
    /// Clustering mode (transitive = pairtools scipy backend).
    #[arg(long, value_enum, default_value_t = ClusteringArg::Transitive)]
    pub clustering: ClusteringArg,
    /// pairtools backend name (alias for --clustering).
    #[arg(long, value_enum, conflicts_with = "clustering")]
    pub backend: Option<BackendArg>,
    /// Add a `parent_readID` column to duplicates.
    #[arg(long)]
    pub keep_parent_id: bool,
    /// Extra column pair (names or 0-based indices) that must match between
    /// duplicates, e.g. --extra-col-pair phase1 phase2. May be repeated.
    #[arg(long = "extra-col-pair", num_args = 2, value_names = ["COLUMN1", "COLUMN2"])]
    pub extra_col_pair: Vec<String>,
}

impl DedupOpts {
    pub(super) fn config(
        &self,
        cols: &crate::pairs::ColumnMap,
        name: String,
    ) -> Result<DedupConfig> {
        let clustering = match self.backend {
            Some(BackendArg::Cython) => Clustering::Greedy,
            Some(_) => Clustering::Transitive,
            None => match self.clustering {
                ClusteringArg::Transitive => Clustering::Transitive,
                ClusteringArg::Greedy => Clustering::Greedy,
            },
        };
        Ok(DedupConfig {
            max_mismatch: self.max_mismatch,
            method: match self.method {
                MethodArg::Max => Method::Max,
                MethodArg::Sum => Method::Sum,
            },
            clustering,
            keep_parent_id: self.keep_parent_id,
            extra_col_pairs: resolve_extra_col_pairs(&self.extra_col_pair, cols)?,
            readid_col: cols.readid,
            input_name: name,
        })
    }
}

/// Output routing for dedup results.
pub struct DedupOutputs {
    /// Deduplicated pairs (`None` = dropped).
    pub main: Option<PairsWriter>,
    /// Duplicates: `Main` means "write into the main output".
    pub dups: Route,
    /// Unmapped pairs.
    pub unmapped: Route,
    /// Whether to mark duplicates as `DD`.
    pub mark_dups: bool,
    /// Whether to append the parent read ID to duplicates.
    pub keep_parent_id: bool,
    /// pairtools cython-backend semantics: only duplicates carry a parent id.
    /// Otherwise (scipy backend) kept pairs carry their own read id when
    /// duplicates share the output stream and unmapped pairs an empty one.
    pub parent_only_on_dups: bool,
    /// Column index of `readID`.
    pub readid_col: usize,
    /// Pair type column (for `DD` marking).
    pub pair_type_col: Option<usize>,
    /// Embedded SAM column for each side, when present.
    pub sam_cols: [Option<usize>; 2],
    /// Statistics accumulator.
    pub stats: Option<StatsAccumulator>,
    /// Scratch buffer for rewritten lines.
    pub scratch: Vec<u8>,
}

/// Where a class of records goes.
pub enum Route {
    /// Dropped.
    Drop,
    /// Written to the main output.
    Main,
    /// Written to the duplicates output.
    Dups,
    /// Written to a dedicated writer.
    Own(PairsWriter),
}

pub(super) struct DedupDestinations {
    pub(super) main: Option<usize>,
    pub(super) dups: Option<usize>,
    pub(super) unmapped: Option<usize>,
}

impl DedupDestinations {
    pub(super) fn open(
        &self,
        plan: &OutputPlan,
        res: &Resources,
        header: &crate::pairs::Header,
        keep_parent: bool,
        send_header_to: &str,
    ) -> Result<(Option<PairsWriter>, Route, Route)> {
        let mut dups_header = header.clone();
        if keep_parent && !header.is_empty() {
            dups_header.append_columns(&["parent_readID".to_string()]);
        }
        let send_main = matches!(send_header_to, "both" | "dedup");
        let send_dups = matches!(send_header_to, "both" | "dups");
        let shared = self.main.is_some() && self.main == self.dups;
        let open = |id, with_header, header: &crate::pairs::Header| {
            let mut writer = res.open_writer(plan.path(id))?;
            if with_header {
                writer.write_header(header)?;
            }
            Ok::<_, KiraError>(writer)
        };
        let main = self
            .main
            .map(|id| {
                open(
                    id,
                    send_main || (shared && send_dups),
                    if shared { &dups_header } else { header },
                )
            })
            .transpose()?;
        let dups = match self.dups {
            None => Route::Drop,
            Some(_) if shared => Route::Main,
            Some(id) => Route::Own(open(id, send_dups, &dups_header)?),
        };
        let unmapped = match self.unmapped {
            None => Route::Drop,
            Some(id) if self.main == Some(id) => Route::Main,
            Some(id) if self.dups == Some(id) => Route::Dups,
            Some(id) => Route::Own(open(id, true, header)?),
        };
        Ok((main, dups, unmapped))
    }
}

impl DedupOutputs {
    /// Route one emitted record.
    pub fn handle(&mut self, e: Emitted<'_>) -> Result<()> {
        match &e.outcome {
            Outcome::Unmapped => {
                if let Some(s) = self.stats.as_mut() {
                    s.observe(e.key, None, false);
                }
                let has_parent_column = matches!(self.unmapped, Route::Dups)
                    || (matches!(self.unmapped, Route::Main) && matches!(self.dups, Route::Main));
                let line: &[u8] = if self.keep_parent_id && has_parent_column {
                    self.scratch.clear();
                    self.scratch.extend_from_slice(e.line);
                    self.scratch.push(b'\t');
                    &self.scratch
                } else {
                    e.line
                };
                match &mut self.unmapped {
                    Route::Drop => {}
                    Route::Main => {
                        if let Some(w) = self.main.as_mut() {
                            w.write_line(line)?;
                        }
                    }
                    Route::Dups => {
                        if let Route::Own(w) = &mut self.dups {
                            w.write_line(line)?;
                        } else if let Some(w) = self.main.as_mut() {
                            w.write_line(line)?;
                        }
                    }
                    Route::Own(w) => w.write_line(line)?,
                }
            }
            Outcome::Unique => {
                if let Some(s) = self.stats.as_mut() {
                    s.observe(e.key, None, false);
                }
                let shared = matches!(self.dups, Route::Main);
                if self.keep_parent_id && shared {
                    let mut ends = Vec::with_capacity(16);
                    crate::pairs::record::split_fields(e.line, &mut ends);
                    let rec = crate::pairs::record::PairRecordRef::new(e.line, &ends);
                    self.scratch.clear();
                    self.scratch.extend_from_slice(e.line);
                    self.scratch.push(b'\t');
                    if !self.parent_only_on_dups {
                        self.scratch
                            .extend_from_slice(rec.field(self.readid_col).unwrap_or(b""));
                    }
                    if let Some(w) = self.main.as_mut() {
                        w.write_line(&self.scratch)?;
                    }
                } else if let Some(w) = self.main.as_mut() {
                    w.write_line(e.line)?;
                }
            }
            Outcome::Duplicate { parent } => {
                if let Some(s) = self.stats.as_mut() {
                    s.observe(e.key, if self.mark_dups { Some(b"DD") } else { None }, true);
                }
                let writer: Option<&mut PairsWriter> = match &mut self.dups {
                    Route::Drop => None,
                    Route::Main | Route::Dups => self.main.as_mut(),
                    Route::Own(w) => Some(w),
                };
                if let Some(w) = writer {
                    let scratch = &mut self.scratch;
                    if self.mark_dups {
                        mark_pairsam_dup(e.line, self.pair_type_col, self.sam_cols, scratch)?;
                    } else {
                        scratch.clear();
                        scratch.extend_from_slice(e.line);
                    }
                    if self.keep_parent_id {
                        scratch.push(b'\t');
                        scratch.extend_from_slice(parent);
                    }
                    w.write_line(scratch)?;
                }
            }
        }
        Ok(())
    }

    /// Finish all writers.
    pub fn finish(self) -> Result<Option<StatsAccumulator>> {
        if let Some(w) = self.main {
            w.finish()?;
        }
        if let Route::Own(w) = self.dups {
            w.finish()?;
        }
        if let Route::Own(w) = self.unmapped {
            w.finish()?;
        }
        Ok(self.stats)
    }
}

/// Resolve `--extra-col-pair` arguments to column index pairs.
pub fn resolve_extra_col_pairs(
    args: &[String],
    cols: &crate::pairs::columns::ColumnMap,
) -> Result<Vec<(usize, usize)>> {
    let mut out = Vec::new();
    for pair in args.chunks(2) {
        if pair.len() != 2 {
            return Err(KiraError::arg("--extra-col-pair needs two columns"));
        }
        out.push((cols.require(&pair[0])?, cols.require(&pair[1])?));
    }
    Ok(out)
}

/// Run `dedup`.
pub fn run(a: DedupArgs, ctx: &Context) -> Result<()> {
    let res = Resources::from_opts(&a.res)?;
    let mut metrics = Metrics::start();
    let mark_dups = a.mark_dups && !a.no_mark_dups;
    let input = stdio_path(&a.input);
    let reader = PairsReader::open_with_block_size(
        input,
        res.io_threads,
        res.budget.block_size(res.threads),
    )?;
    let (mut header, cols, body) = reader.into_parts();
    let cfg = a.dedup.config(&cols, body.name().to_string())?;
    if !header.is_sorted() && !header.is_empty() {
        log::warn!(
            "pairs file appears not to be sorted (no #sorted: header); dedup might produce wrong results"
        );
    }
    append_pg(&mut header, "dedup", ctx)?;
    let mut plan = OutputPlan::default();
    let out_path = stdio_path(&a.output);
    let main = plan.add("--output", out_path, &[])?;
    let dups = a
        .output_dups
        .as_ref()
        .map(|_| {
            plan.add(
                "--output-dups",
                stdio_path(&a.output_dups).or(out_path),
                &[main],
            )
        })
        .transpose()?;
    let mut share = vec![main];
    share.extend(dups);
    let unmapped = a
        .output_unmapped
        .as_ref()
        .map(|_| {
            plan.add(
                "--output-unmapped",
                stdio_path(&a.output_unmapped).or(out_path),
                &share,
            )
        })
        .transpose()?;
    let stat_id = a
        .output_stats
        .as_ref()
        .map(|_| plan.add("--output-stats", stdio_path(&a.output_stats), &[]))
        .transpose()?;
    plan.prepare()?;
    let (main, dups, unmapped) = DedupDestinations {
        main: Some(main),
        dups,
        unmapped,
    }
    .open(&plan, &res, &header, cfg.keep_parent_id, &a.send_header_to)?;
    let dict = new_dict();
    let stats = a.output_stats.as_ref().map(|_| {
        StatsAccumulator::new(
            DistBins::new(a.n_dist_bins_decade),
            dict.get(crate::chroms::UNMAPPED_CHROM),
        )
    });
    let mut outputs = DedupOutputs {
        main,
        dups,
        unmapped,
        mark_dups,
        keep_parent_id: cfg.keep_parent_id,
        parent_only_on_dups: cfg.clustering == Clustering::Greedy,
        readid_col: cols.readid,
        pair_type_col: cols.pair_type,
        sam_cols: [cols.index_of("sam1"), cols.index_of("sam2")],
        stats,
        scratch: Vec::with_capacity(256),
    };
    let mut deduper = Deduper::new(cfg, &dict).with_memory_limit(res.budget.records);
    let cols = Arc::new(cols);
    let mut parser = OrderedParser::with_depth(
        body,
        Arc::clone(&cols),
        Arc::clone(&dict),
        res.threads,
        res.budget.channel_depth(res.threads),
    );
    let mut progress = Progress::new(ctx.progress, std::time::Duration::from_secs(5));
    let t0 = Instant::now();
    let mut records = 0u64;
    let mut sink = |e: Emitted<'_>| outputs.handle(e);
    while let Some(chunk) = parser.next_chunk()? {
        for e in &chunk.entries {
            records += 1;
            deduper.push(&e.key, chunk.line(e), e.key.seq, &mut sink)?;
        }
        progress.tick(records, parser.bytes_read());
    }
    deduper.finish(&mut sink)?;
    let dm = deduper.metrics().clone();
    let bytes_read = parser.bytes_read();
    drop(parser);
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
        std::io::Write::write_all(&mut w, text.as_bytes())?;
        w.finish()?;
    }
    plan.publish()?;
    progress.finish(records, bytes_read);
    if ctx.metrics {
        metrics.set("records_read", dm.records);
        metrics.set("records_unmapped", dm.unmapped);
        metrics.set("duplicates", dm.duplicates);
        metrics.set("dedup_peak_state_bytes", dm.peak_state_bytes);
        metrics.set("bytes_read", bytes_read);
        metrics.set("peak_pending_records", dm.peak_pending);
        metrics.set("peak_window_records", dm.peak_window);
        metrics.set_f("dedup_seconds", t0.elapsed().as_secs_f64());
        metrics.finalize();
        metrics.print();
    }
    Ok(())
}
