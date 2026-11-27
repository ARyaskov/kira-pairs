//! `kira-pairs flip`.

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Seek, Write};
use std::path::PathBuf;
use std::sync::Arc;

use clap::Args;

use crate::chroms::{ChromOrder, ChromSizes};
use crate::cli::ResourceOpts;
use crate::cli::common::{Context, Resources, append_pg, new_dict, stdio_path};
use crate::cli::output::OutputPlan;
use crate::error::{KiraError, Result};
use crate::flip::Flipper;
use crate::metrics::{Metrics, Progress};
use crate::pairs::parallel::OrderedParser;
use crate::pairs::reader::PairsReader;
use crate::pairs::record::{PairRecordRef, split_fields};
use crate::pairs::{Header, PairsWriter};

/// Arguments for `flip`.
#[derive(Debug, Args)]
pub struct FlipArgs {
    /// Input .pairs file; `-` or omitted = stdin.
    pub input: Option<PathBuf>,
    /// Output file; `-` or omitted = stdout.
    #[arg(short, long, value_name = "FILE")]
    pub output: Option<PathBuf>,
    /// Chromosome order: a chrom.sizes-like file whose first column lists
    /// chromosome names.
    #[arg(short = 'c', long, value_name = "FILE")]
    pub chroms_path: PathBuf,
    /// Resource options.
    #[command(flatten)]
    pub res: ResourceOpts,
}

/// Run `flip`.
pub fn run(a: FlipArgs, ctx: &Context) -> Result<()> {
    let res = Resources::from_opts(&a.res)?;
    let mut metrics = Metrics::start();
    let cs = ChromSizes::from_path(&a.chroms_path)?;
    let order = ChromOrder::from_chromsizes(&cs);
    let reader = PairsReader::open_with_block_size(
        stdio_path(&a.input),
        res.io_threads,
        res.budget.block_size(res.threads),
    )?;
    let (mut header, cols, body) = reader.into_parts();
    append_pg(&mut header, "flip", ctx)?;
    header.mark_upper_triangle(&order);
    let dict = new_dict();
    let mut flipper = Flipper::new(order, &cols, Arc::clone(&dict));
    let mut plan = OutputPlan::default();
    let main = plan.add("--output", stdio_path(&a.output), &[])?;
    plan.prepare()?;
    let mut writer = res.open_writer(plan.path(main))?;
    // The header goes first even on stdout. Defer it until a changed key
    // invalidates the declared order, or until EOF confirms it survived.
    let mut deferred = if header
        .field("sorted")
        .is_some_and(|order| !matches!(order.trim(), "" | "none"))
    {
        let file = if let Some(dir) = &res.tmpdir {
            std::fs::create_dir_all(dir).map_err(|e| KiraError::io(dir, e))?;
            tempfile::tempfile_in(dir).map_err(|e| KiraError::io(dir, e))?
        } else {
            tempfile::tempfile()?
        };
        Some(BufWriter::new(file))
    } else {
        writer.write_header(&header)?;
        None
    };
    let mut parser = OrderedParser::with_depth(
        body,
        Arc::new(cols),
        Arc::clone(&dict),
        res.threads,
        res.budget.channel_depth(res.threads),
    );
    let mut progress = Progress::new(ctx.progress, std::time::Duration::from_secs(5));
    let mut ends = Vec::with_capacity(32);
    let mut out = Vec::with_capacity(256);
    let mut records = 0u64;
    let mut flipped = 0u64;
    while let Some(chunk) = parser.next_chunk()? {
        for e in &chunk.entries {
            let line = chunk.line(e);
            if flipper.needs_flip(&e.key) {
                if let Some(spool) = deferred.take() {
                    header.set_field("sorted", "none");
                    write_deferred(&mut writer, &header, spool)?;
                }
                split_fields(line, &mut ends);
                flipper.flip_line(&PairRecordRef::new(line, &ends), &mut out);
                writer.write_line(&out)?;
                flipped += 1;
            } else if let Some(spool) = deferred.as_mut() {
                spool.write_all(line)?;
                spool.write_all(b"\n")?;
            } else {
                writer.write_line(line)?;
            }
        }
        records += chunk.entries.len() as u64;
        progress.tick(records, parser.bytes_read());
    }
    let bytes_read = parser.bytes_read();
    drop(parser);
    if let Some(spool) = deferred.take() {
        write_deferred(&mut writer, &header, spool)?;
    }
    let bytes_written = writer.finish()?;
    plan.publish()?;
    progress.finish(records, bytes_read);
    if ctx.metrics {
        metrics.set("records_read", records);
        metrics.set("records_flipped", flipped);
        metrics.set("bytes_read", bytes_read);
        metrics.set("bytes_written", bytes_written);
        metrics.finalize();
        metrics.print();
    }
    Ok(())
}

fn write_deferred(
    writer: &mut PairsWriter,
    header: &Header,
    mut spool: BufWriter<File>,
) -> Result<()> {
    spool.flush()?;
    let file = spool.get_mut();
    file.rewind()?;
    writer.write_header(header)?;
    let mut reader = BufReader::new(file);
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            return Ok(());
        }
        writer.write_raw(buf)?;
        let len = buf.len();
        reader.consume(len);
    }
}
