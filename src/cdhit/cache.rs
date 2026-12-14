use anyhow::{ensure, Context, Result};
use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::process::Command;

pub(super) struct Entry(PathBuf);

fn digest(path: &Path) -> Result<String> {
    let mut hash = Sha256::new();
    let mut input = File::open(path).with_context(|| format!("Opening {}", path.display()))?;
    std::io::copy(&mut input, &mut hash)?;
    Ok(format!("{:x}", hash.finalize()))
}

impl Entry {
    pub(super) fn for_command(command: &Command, input: &str) -> Result<Option<Self>> {
        let Some(root) = std::env::var_os("RUSTAROO_CDHIT_CACHE") else {
            return Ok(None);
        };
        ensure!(!root.is_empty(), "RUSTAROO_CDHIT_CACHE cannot be empty");
        let binary = which::which(command.get_program())?;
        let key = Self::key(command, Path::new(input), &binary)?;
        Ok(Some(Self(PathBuf::from(root).join(key))))
    }

    fn key(command: &Command, input: &Path, binary: &Path) -> Result<String> {
        let mut key = Sha256::new();
        key.update(b"rustaroo-cdhit-v1\0");
        key.update(digest(binary)?);
        key.update(digest(input)?);
        // Temporary input/output paths vary between runs. All other options,
        // including thread count, are part of the operation's identity.
        let mut args = command.get_args();
        for expected in ["-i", "-o"] {
            ensure!(
                args.next() == Some(expected.as_ref()) && args.next().is_some(),
                "Unexpected CD-HIT command layout"
            );
        }
        for arg in std::iter::once(command.get_program()).chain(args) {
            key.update(arg.as_encoded_bytes());
            key.update([0]);
        }
        let mut settings: Vec<_> = std::env::vars_os()
            .filter(|(name, _)| {
                let name = name.as_encoded_bytes();
                name.starts_with(b"OMP_") || name.starts_with(b"GOMP_") || name.starts_with(b"KMP_")
            })
            .collect();
        settings.sort();
        for (name, value) in settings {
            key.update(name.as_encoded_bytes());
            key.update([0]);
            key.update(value.as_encoded_bytes());
            key.update([0]);
        }
        Ok(format!("{:x}", key.finalize()))
    }

    fn checksums(dir: &Path) -> Result<String> {
        Ok(format!(
            "{}\n{}\n",
            digest(&dir.join("representatives"))?,
            digest(&dir.join("members"))?
        ))
    }

    pub(super) fn restore(&self, output: &str) -> Result<bool> {
        if !self.0.try_exists()? {
            return Ok(false);
        }
        ensure!(
            fs::read_to_string(self.0.join("sha256"))? == Self::checksums(&self.0)?,
            "Corrupt CD-HIT cache entry {}",
            self.0.display()
        );
        fs::copy(self.0.join("representatives"), output)?;
        fs::copy(self.0.join("members"), format!("{output}.clstr"))?;
        Ok(true)
    }

    pub(super) fn publish(&self, output: &str) -> Result<()> {
        let root = self.0.parent().context("Missing cache directory")?;
        fs::create_dir_all(root)?;
        let pending = tempfile::tempdir_in(root)?;
        fs::copy(output, pending.path().join("representatives"))?;
        fs::copy(format!("{output}.clstr"), pending.path().join("members"))?;
        let sums = Self::checksums(pending.path())?;
        fs::write(pending.path().join("sha256"), &sums)?;
        if let Err(error) = fs::rename(pending.path(), &self.0) {
            if !self.0.try_exists()? {
                return Err(error.into());
            }
            // Another writer may have finished a nondeterministic pass first.
            ensure!(
                Self::checksums(&self.0)? == sums
                    && fs::read_to_string(self.0.join("sha256"))? == sums,
                "Conflicting concurrent CD-HIT cache results at {}",
                self.0.display()
            );
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cache_identity_ignores_paths_but_not_order_parameters_or_executable() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let binary = dir.path().join("tool");
        let input = dir.path().join("input");
        fs::write(&binary, "tool-v1")?;
        fs::write(&input, ">a\nAAA\n>b\nCCC\n")?;
        let key = |path: &str, threads: &str| {
            let mut command = Command::new("cd-hit");
            command.args(["-i", path, "-o", path, "-T", threads]);
            Entry::key(&command, &input, &binary)
        };
        let original = key("one", "14")?;
        assert_eq!(original, key("two", "14")?);
        assert_ne!(original, key("one", "1")?);
        fs::write(&input, ">b\nCCC\n>a\nAAA\n")?;
        assert_ne!(original, key("one", "14")?);
        fs::write(&input, ">a\nAAA\n>b\nCCC\n")?;
        fs::write(&binary, "tool-v2")?;
        assert_ne!(original, key("one", "14")?);
        Ok(())
    }

    #[test]
    fn restores_both_files_and_rejects_changed_membership() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let entry = Entry(dir.path().join("cache"));
        let output = dir.path().join("output");
        let output = output.to_str().unwrap();
        let members = format!("{output}.clstr");
        assert!(!entry.restore(output)?);
        fs::write(output, "representative")?;
        fs::write(&members, "assignment")?;
        entry.publish(output)?;
        fs::write(output, "other")?;
        fs::write(&members, "other")?;
        assert!(entry.restore(output)?);
        assert_eq!(fs::read_to_string(output)?, "representative");
        assert_eq!(fs::read_to_string(&members)?, "assignment");
        fs::write(entry.0.join("members"), "different")?;
        assert!(entry.restore(output).is_err());
        Ok(())
    }
}
