//! Hash aggregation with spill-to-disk and merge-reduce.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::error::{KiraError, Result};
use crate::io::temp::TempManager;

const ENTRY_BYTES: u64 = 24;
// HashMap overhead is roughly 2x the payload.
const ENTRY_COST: u64 = ENTRY_BYTES * 3;
const RUN_READ_BUFFER: usize = 16 * 1024;
type Pixel = (u64, u64, u64);

/// Streaming aggregator for one resolution.
pub struct Aggregator {
    resolution: u64,
    map: HashMap<(u64, u64), u64>,
    cap: usize,
    fan_in: usize,
    runs: Vec<PathBuf>,
    temp: Arc<TempManager>,
}

impl Aggregator {
    /// Aggregator with an in-memory budget in bytes.
    pub fn new(resolution: u64, memory_bytes: u64, temp: Arc<TempManager>) -> Self {
        let cap = ((memory_bytes / ENTRY_COST) as usize).max(1024);
        Self {
            resolution,
            map: HashMap::with_capacity(cap.min(1 << 20)),
            cap,
            fan_in: (memory_bytes as usize / (4 * RUN_READ_BUFFER)).clamp(2, 32),
            runs: Vec::new(),
            temp,
        }
    }

    /// Resolution in bp.
    pub fn resolution(&self) -> u64 {
        self.resolution
    }

    /// Count one contact.
    #[inline]
    pub fn add(&mut self, b1: u64, b2: u64) -> Result<()> {
        *self.map.entry((b1, b2)).or_insert(0) += 1;
        if self.map.len() >= self.cap {
            self.spill()?;
        }
        Ok(())
    }

    fn sorted_entries(&mut self) -> Vec<(u64, u64, u64)> {
        let mut v: Vec<(u64, u64, u64)> = self.map.drain().map(|((a, b), n)| (a, b, n)).collect();
        v.sort_unstable();
        v
    }

    fn spill(&mut self) -> Result<()> {
        let entries = self.sorted_entries();
        let path = self.temp.next_path("bins");
        write_run(&path, &self.temp, entries.iter().copied().map(Ok))?;
        log::info!(
            "spilled {} bin entries at {} bp",
            entries.len(),
            self.resolution
        );
        self.runs.push(path);
        Ok(())
    }

    /// Finish and return a sorted, reduced table.
    pub fn finish(mut self) -> Result<BinTable> {
        let memory = self.sorted_entries();
        while self.runs.len() > self.fan_in {
            let mut next = Vec::new();
            for group in self.runs.chunks(self.fan_in) {
                if group.len() == 1 {
                    next.push(group[0].clone());
                    continue;
                }
                let path = self.temp.next_path("bin-merge");
                let mut table = BinTable::new(group.to_vec(), Vec::new(), Arc::clone(&self.temp));
                write_run(
                    &path,
                    &self.temp,
                    std::iter::from_fn(|| table.next_row().transpose()),
                )?;
                next.push(path);
            }
            self.runs = next;
        }
        Ok(BinTable::new(self.runs, memory, self.temp))
    }
}

fn write_run(
    path: &Path,
    temp: &TempManager,
    rows: impl IntoIterator<Item = Result<Pixel>>,
) -> Result<()> {
    let file = File::create(path).map_err(|e| KiraError::io(path, e))?;
    let mut writer = BufWriter::with_capacity(64 * 1024, file);
    let mut bytes = 0;
    for row in rows {
        let (a, b, count) = row?;
        let mut encoded = [0; ENTRY_BYTES as usize];
        encoded[..8].copy_from_slice(&a.to_le_bytes());
        encoded[8..16].copy_from_slice(&b.to_le_bytes());
        encoded[16..].copy_from_slice(&count.to_le_bytes());
        writer
            .write_all(&encoded)
            .map_err(|e| KiraError::io(path, e))?;
        bytes += ENTRY_BYTES;
    }
    writer.flush().map_err(|e| KiraError::io(path, e))?;
    temp.add_bytes(bytes);
    Ok(())
}

struct FileSource {
    path: PathBuf,
    inp: BufReader<File>,
    cur: Option<(u64, u64, u64)>,
}

impl FileSource {
    fn open(path: &Path) -> Result<Self> {
        let f = File::open(path).map_err(|e| KiraError::io(path, e))?;
        let mut s = Self {
            path: path.to_path_buf(),
            inp: BufReader::with_capacity(RUN_READ_BUFFER, f),
            cur: None,
        };
        s.advance()?;
        Ok(s)
    }

    fn advance(&mut self) -> Result<()> {
        let mut buf = [0u8; 24];
        let mut n = 0;
        while n < 24 {
            match self.inp.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(KiraError::io(&self.path, e)),
            }
        }
        self.cur = match n {
            0 => None,
            24 => Some((
                u64::from_le_bytes(buf[..8].try_into().unwrap_or([0; 8])),
                u64::from_le_bytes(buf[8..16].try_into().unwrap_or([0; 8])),
                u64::from_le_bytes(buf[16..].try_into().unwrap_or([0; 8])),
            )),
            _ => {
                return Err(KiraError::RunFile {
                    path: self.path.clone(),
                    message: "truncated bin run".into(),
                });
            }
        };
        Ok(())
    }
}

struct MemorySource {
    entries: Vec<(u64, u64, u64)>,
    pos: usize,
}

enum Source {
    File(FileSource),
    Memory(MemorySource),
}

impl Source {
    fn head(&self) -> Option<(u64, u64, u64)> {
        match self {
            Source::File(f) => f.cur,
            Source::Memory(m) => m.entries.get(m.pos).copied(),
        }
    }

    fn advance(&mut self) -> Result<()> {
        match self {
            Source::File(f) => f.advance(),
            Source::Memory(m) => {
                m.pos += 1;
                Ok(())
            }
        }
    }
}

/// Sorted `(bin1, bin2, count)` rows, merge-reduced lazily.
pub struct BinTable {
    sources: Vec<Source>,
    heads: BinaryHeap<Reverse<(u64, u64, usize, u64)>>,
    initialised: bool,
    temp: Arc<TempManager>,
    runs: Vec<PathBuf>,
}

impl BinTable {
    fn new(runs: Vec<PathBuf>, memory: Vec<Pixel>, temp: Arc<TempManager>) -> Self {
        Self {
            sources: vec![Source::Memory(MemorySource {
                entries: memory,
                pos: 0,
            })],
            heads: BinaryHeap::new(),
            initialised: false,
            temp,
            runs,
        }
    }

    fn push_head(&mut self, index: usize) {
        if let Some((a, b, count)) = self.sources[index].head() {
            self.heads.push(Reverse((a, b, index, count)));
        }
    }

    /// Next row, summing equal keys across sources.
    pub fn next_row(&mut self) -> Result<Option<Pixel>> {
        if !self.initialised {
            let files = self
                .runs
                .iter()
                .map(|path| FileSource::open(path).map(Source::File))
                .collect::<Result<Vec<_>>>()?;
            self.sources.extend(files);
            for i in 0..self.sources.len() {
                self.push_head(i);
            }
            self.initialised = true;
        }
        let Some(&Reverse((a, b, _, _))) = self.heads.peek() else {
            return Ok(None);
        };
        let mut total = 0;
        while let Some(&Reverse((x, y, index, count))) = self.heads.peek() {
            if (x, y) != (a, b) {
                break;
            }
            self.heads.pop();
            total += count;
            self.sources[index].advance()?;
            self.push_head(index);
        }
        Ok(Some((a, b, total)))
    }

    /// Clone for tests: only valid before iteration starts and for
    /// memory-only tables.
    #[cfg(test)]
    pub(crate) fn clone_for_test(&self) -> BinTable {
        let sources = self
            .sources
            .iter()
            .map(|s| match s {
                Source::Memory(m) => Source::Memory(MemorySource {
                    entries: m.entries.clone(),
                    pos: m.pos,
                }),
                Source::File(f) => Source::File(FileSource::open(&f.path).unwrap()),
            })
            .collect();
        BinTable {
            sources,
            heads: BinaryHeap::new(),
            initialised: false,
            temp: Arc::clone(&self.temp),
            runs: Vec::new(),
        }
    }
}

impl Drop for BinTable {
    fn drop(&mut self) {
        self.sources.clear();
        for p in &self.runs {
            self.temp.remove(p);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spills_and_reduces() {
        let temp = Arc::new(TempManager::new(None, "kira-bin-test").unwrap());
        let mut agg = Aggregator::new(10, 1, Arc::clone(&temp));
        agg.cap = 100;
        agg.fan_in = 2;
        for round in 0..5 {
            for i in 0..250u64 {
                agg.add(i % 37, i % 11 + round).unwrap();
            }
        }
        assert!(agg.runs.len() > 2);
        let mut t = agg.finish().unwrap();
        assert!(t.runs.len() <= 2);
        let mut total = 0;
        let mut prev = None;
        while let Some((a, b, n)) = t.next_row().unwrap() {
            if let Some(p) = prev {
                assert!(p < (a, b));
            }
            prev = Some((a, b));
            total += n;
        }
        assert_eq!(total, 1250);
    }
}
