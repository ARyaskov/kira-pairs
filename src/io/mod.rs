//! I/O building blocks: large block reads, compression auto-detection,
//! a parallel BGZF codec and temporary-file management.

pub mod bgzf;
pub mod buffered;
pub mod compression;
pub mod temp;

pub use compression::{
    Compression, FinishWrite, InputSource, open_input, open_output, output_compression_for_path,
};

/// Credits cover queued work until its result is consumed in order.
pub(crate) fn block_credits(
    limit: usize,
) -> (
    crossbeam_channel::Sender<()>,
    crossbeam_channel::Receiver<()>,
) {
    let (tx, rx) = crossbeam_channel::bounded(limit);
    for _ in 0..limit {
        tx.try_send(()).expect("credit channel has capacity");
    }
    (tx, rx)
}
