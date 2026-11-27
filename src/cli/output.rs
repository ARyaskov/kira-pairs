//! Output validation and staging for commands with several writers.

use std::path::{Path, PathBuf};

use crate::error::{KiraError, Result};
use crate::io::compression::same_output;

#[derive(Default)]
pub(super) struct OutputPlan {
    outputs: Vec<Output>,
}

struct Output {
    label: &'static str,
    path: Option<PathBuf>,
    temporary: Option<tempfile::NamedTempFile>,
}

impl OutputPlan {
    /// Register a destination. Only outputs in `share_with` may share a writer.
    pub(super) fn add(
        &mut self,
        label: &'static str,
        path: Option<&Path>,
        share_with: &[usize],
    ) -> Result<usize> {
        if let Some((id, other)) = self
            .outputs
            .iter()
            .enumerate()
            .find(|(_, output)| same_output(path, output.path.as_deref()))
        {
            if share_with.contains(&id) {
                return Ok(id);
            }
            return Err(KiraError::arg(format!(
                "{label} and {} target the same destination",
                other.label
            )));
        }
        let id = self.outputs.len();
        self.outputs.push(Output {
            label,
            path: path.map(Path::to_path_buf),
            temporary: None,
        });
        Ok(id)
    }

    /// Stage regular files beside their destination so publication can rename them.
    pub(super) fn prepare(&mut self) -> Result<()> {
        for output in &mut self.outputs {
            let Some(path) = &mut output.path else {
                continue;
            };
            let suffix = path.extension().map(|extension| {
                let mut suffix = std::ffi::OsString::from(".");
                suffix.push(extension);
                suffix
            });
            match std::fs::metadata(&*path) {
                Ok(metadata) if !metadata.is_file() => continue,
                Ok(_) => {
                    *path = path.canonicalize().map_err(|e| KiraError::io(&*path, e))?;
                }
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => {}
                Err(e) => return Err(KiraError::io(&*path, e)),
            }
            let dir = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let mut builder = tempfile::Builder::new();
            if let Some(suffix) = &suffix {
                builder.suffix(suffix);
            }
            output.temporary = Some(
                builder
                    .tempfile_in(dir)
                    .map_err(|e| KiraError::io(&*path, e))?,
            );
        }
        Ok(())
    }

    pub(super) fn path(&self, id: usize) -> Option<&Path> {
        let output = &self.outputs[id];
        output
            .temporary
            .as_ref()
            .map(|file| file.path())
            .or(output.path.as_deref())
    }

    pub(super) fn publish(self) -> Result<()> {
        for output in self.outputs {
            if let (Some(temp), Some(path)) = (output.temporary, output.path) {
                temp.persist(&path)
                    .map_err(|e| KiraError::io(&path, e.error))?;
            }
        }
        Ok(())
    }
}
