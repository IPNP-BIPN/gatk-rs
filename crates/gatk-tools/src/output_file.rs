//! An output file, left as GATK leaves it by a run that fills it only at its end.
//!
//! GATK opens an output with `CREATE` and `TRUNCATE_EXISTING` and writes into it as it goes. The
//! port writes a [`Scratch`] file, so that a run refused part way leaves the output as it was and
//! one that starts again starts clean, and then puts it in place with what the open would have
//! left: a link still leads to its target, a file that was there keeps its mode and its other
//! names, and a pipe or a device has received the bytes once.

use std::cell::Cell;
use std::fs::File;
use std::io::{self, Write};
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
use std::path::{Path, PathBuf};

use crate::sv_feature_codecs::has_block_compressed_extension;

thread_local! {
    static FILLED: Cell<usize> = const { Cell::new(0) };
}

/// How many outputs this thread has filled for good: put in place at a run's end, or a pipe or a
/// device opened, which gives nothing back. A run during which this grew must not start again.
pub fn filled() -> usize {
    FILLED.get()
}

/// Whether `output` is not a file of its own: a pipe, a device, or this process's own standard
/// output, which stays `/dev/stdout` when the shell sent it to a regular file.
pub fn special(output: &Path) -> bool {
    names(output).any(|name| {
        ["/dev/stdout", "/dev/stderr", "/dev/fd", "/proc"]
            .iter()
            .any(|own| name.starts_with(own))
    }) || std::fs::metadata(output).is_ok_and(|meta| !meta.is_file())
}

/// The name of `output`, then that of each file it leads to through its links.
fn names(output: &Path) -> impl Iterator<Item = PathBuf> {
    std::iter::successors(Some(output.to_path_buf()), |name| {
        Some(name.parent()?.join(name.read_link().ok()?))
    })
    // Linux gives up there on links that lead back to themselves.
    .take(40)
}

/// `VariantContextWriterBuilder.OutputType`: what a writer of variants puts in a file.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VariantFormat {
    Bcf,
    /// Its index is a `.tbi`.
    BlockCompressed,
    Vcf,
    /// Text to a pipe or a device that no name says it is, whose path the index is not given.
    Stream,
}

/// `VariantContextWriterBuilder.determineOutputTypeFromFile`: by the name of `output`, else by that
/// of the file it leads to. `None` where nothing says, which GATK's tools take for [`Vcf`] and
/// Picard's refuse. To be asked before the output is made: a link says nothing until then of a file
/// that is not there.
///
/// [`Vcf`]: VariantFormat::Vcf
pub fn variant_format(output: &str) -> Option<VariantFormat> {
    let named = |path: &Path| {
        let name = path.file_name()?.to_string_lossy();
        if name.ends_with(".bcf") {
            Some(VariantFormat::Bcf)
        } else if has_block_compressed_extension(&name) {
            Some(VariantFormat::BlockCompressed)
        } else {
            name.ends_with(".vcf").then_some(VariantFormat::Vcf)
        }
    };
    let output = Path::new(output);
    named(output)
        .or_else(|| named(&output.canonicalize().ok()?))
        .or_else(|| {
            let meta = output.metadata().ok()?;
            (!meta.is_file() && !meta.is_dir()).then_some(VariantFormat::Stream)
        })
}

/// `output` opened as the reference opens it: made when it is not there, emptied when it is.
pub fn open(output: &Path) -> io::Result<Box<dyn Write + Send>> {
    let special = special(output);
    let opened: Box<dyn Write + Send> =
        if names(output).any(|name| name == Path::new("/dev/stdout")) {
            // Not opened again: on Linux that would start over what is already in the file.
            Box::new(io::stdout())
        } else {
            Box::new(File::create(output)?)
        };
    if special {
        FILLED.set(FILLED.get() + 1);
    }
    Ok(opened)
}

/// `bytes` as the whole of `output`.
pub fn write(output: &Path, bytes: &[u8]) -> io::Result<()> {
    let mut out = open(output)?;
    out.write_all(bytes)?;
    out.flush()
}

/// The file an output's bytes wait in for the run's end. Dropped, it is gone.
pub struct Scratch(tempfile::TempPath);

impl Scratch {
    /// A new file beside `output`, or in the temporary directory when the output is [`special`] or
    /// is there in a directory that takes no new file. An output that cannot be written is refused
    /// now and not at the run's end.
    pub fn create(output: &Path) -> io::Result<(Scratch, File)> {
        // The name is drawn, and drawn again when a file has it: one a killed run left, or one of
        // another run in the same directory, whose process id is this one's in its own container.
        let create = |directory: &Path, mode| -> io::Result<(Scratch, File)> {
            let mut named = tempfile::Builder::new();
            let made = named
                .prefix("gatk-rs.partial-")
                .make_in(directory, |path| {
                    let mut options = File::options();
                    options.write(true).create_new(true).mode(mode).open(path)
                })?;
            let (file, path) = made.into_parts();
            Ok((Scratch(path), file))
        };
        // Others may read the temporary directory.
        let temporary = || create(&std::env::temp_dir(), 0o600);
        if output.is_dir() {
            return Err(io::ErrorKind::IsADirectory.into());
        }
        if special(output) {
            return temporary();
        }
        if output.exists() {
            File::options().write(true).open(output)?;
        }
        match create(output.parent().unwrap_or(Path::new("")), 0o666) {
            Err(_) if output.is_symlink() || output.exists() => temporary(),
            made => made,
        }
    }

    pub fn path(&self) -> &Path {
        &self.0
    }

    /// The finished file becomes `output`, by a rename where that leaves the same thing.
    pub fn put_in_place(self, output: &Path) -> io::Result<()> {
        FILLED.set(FILLED.get() + 1);
        if self.can_replace(output) && std::fs::rename(&self.0, output).is_ok() {
            return Ok(());
        }
        let mut from = io::BufReader::with_capacity(1 << 20, File::open(&self.0)?);
        let mut to = open(output)?;
        io::copy(&mut from, &mut to)?;
        to.flush()
    }

    /// The finished file takes `output`'s name, as the one that Disq joins from its parts does:
    /// what a link of that name leads to, or the file under another name, is left alone.
    pub fn take_name(self, output: &Path) -> io::Result<()> {
        if special(output) || std::fs::rename(&self.0, output).is_err() {
            return self.put_in_place(output);
        }
        FILLED.set(FILLED.get() + 1);
        Ok(())
    }

    /// Whether nothing is lost when this file takes `output`'s name: nothing has it, or a plain
    /// file with no other name, of this one's owner, whose mode this one takes.
    /// shortcut: an old file's access list and extended attributes go; write in place if they matter.
    fn can_replace(&self, output: &Path) -> bool {
        if special(output) {
            return false;
        }
        let (Ok(old), Ok(new)) = (output.symlink_metadata(), self.0.symlink_metadata()) else {
            return true;
        };
        old.is_file()
            && old.nlink() == 1
            && (old.uid(), old.gid()) == (new.uid(), new.gid())
            && std::fs::set_permissions(&self.0, old.permissions()).is_ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::os::unix::fs::{symlink, FileTypeExt, PermissionsExt};

    fn fill(output: &Path, text: &str) -> io::Result<()> {
        let (scratch, mut file) = Scratch::create(output)?;
        file.write_all(text.as_bytes())?;
        scratch.put_in_place(output)
    }

    /// The names this process would once have given its scratch files are other runs' here: one
    /// was killed, one has the same process id in a container of its own.
    #[test]
    fn a_name_that_is_taken_is_passed_over() {
        let name = format!("gatk-output-taken-{}", std::process::id());
        let dir = std::env::temp_dir().join(name);
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let taken = |n| dir.join(format!("gatk-rs.partial-{}-{n}", std::process::id()));
        for n in 0..100 {
            std::fs::write(taken(n), "another run's").unwrap();
        }
        fill(&dir.join("new"), "new").unwrap();
        assert_eq!(std::fs::read_to_string(dir.join("new")).unwrap(), "new");
        for n in 0..100 {
            assert_eq!(std::fs::read_to_string(taken(n)).unwrap(), "another run's");
        }
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 101);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn the_name_says_the_format_or_that_of_the_file_it_leads_to() {
        let dir = std::env::temp_dir().join(format!("gatk-output-type-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let format = |name: &str| variant_format(dir.join(name).to_str().unwrap());
        for name in ["a.vcf.gz", "a.VCF.GZ", "a.vcf.bgzf", "a.gzip", "a.bcf.gz"] {
            assert_eq!(format(name), Some(VariantFormat::BlockCompressed), "{name}");
        }
        assert_eq!(format("a.bcf"), Some(VariantFormat::Bcf));
        assert_eq!(format("a.vcf"), Some(VariantFormat::Vcf));
        for name in ["a.txt", "a.VCF", "a.BCF"] {
            assert_eq!(format(name), None, "{name}");
        }
        for (link, target, expected) in [
            ("one", "there.vcf.gz", VariantFormat::BlockCompressed),
            ("two", "there.bcf", VariantFormat::Bcf),
            ("three.vcf", "there.bcf", VariantFormat::Vcf),
            ("four", "/dev/null", VariantFormat::Stream),
        ] {
            symlink(target, dir.join(link)).unwrap();
            if !target.starts_with('/') {
                std::fs::write(dir.join(target), "").unwrap();
            }
            assert_eq!(format(link), Some(expected), "{link}");
        }
        symlink("not there.vcf.gz", dir.join("five")).unwrap();
        assert_eq!(format("five"), None);
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Each kind of output receives the bytes and stays what it was, as an open that truncates
    /// leaves it; a scratch file is never left behind.
    #[test]
    fn an_output_stays_what_it_was() {
        let dir = std::env::temp_dir().join(format!("gatk-output-file-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("locked")).unwrap();
        let path = |name: &str| dir.join(name);
        let read = |name: &str| std::fs::read_to_string(path(name)).unwrap();
        let mode = |name: &str, mode| {
            std::fs::set_permissions(path(name), PermissionsExt::from_mode(mode)).unwrap()
        };

        fill(&path("new"), "new").unwrap();
        assert_eq!(read("new"), "new");

        std::fs::write(path("target"), "a longer old text").unwrap();
        symlink("target", path("link")).unwrap();
        fill(&path("link"), "linked").unwrap();
        assert!(path("link").is_symlink());
        assert_eq!(read("target"), "linked");

        symlink("made", path("dangling")).unwrap();
        fill(&path("dangling"), "made").unwrap();
        assert!(path("dangling").is_symlink());
        assert_eq!(read("made"), "made");

        std::fs::write(path("one"), "a longer old text").unwrap();
        std::fs::hard_link(path("one"), path("other")).unwrap();
        fill(&path("one"), "both").unwrap();
        assert_eq!((read("one"), read("other")), ("both".into(), "both".into()));

        std::fs::write(path("group"), "old").unwrap();
        mode("group", 0o660);
        fill(&path("group"), "kept").unwrap();
        let kept = std::fs::metadata(path("group")).unwrap().permissions();
        assert_eq!((kept.mode() & 0o777, read("group")), (0o660, "kept".into()));

        for (name, old, kept) in [
            ("link", "target", "linked"),
            ("dangling", "made", "made"),
            ("one", "other", "both"),
        ] {
            let (scratch, mut file) = Scratch::create(&path(name)).unwrap();
            file.write_all(b"in its place").unwrap();
            scratch.take_name(&path(name)).unwrap();
            assert!(!path(name).is_symlink());
            assert_eq!(
                (read(name), read(old)),
                ("in its place".into(), kept.into())
            );
        }

        // A scratch file that is dropped leaves the output alone.
        drop(Scratch::create(&path("group")).unwrap());
        assert_eq!(read("group"), "kept");
        assert!(Scratch::create(&dir).is_err());

        let made = std::process::Command::new("mkfifo")
            .arg(path("pipe"))
            .status();
        assert!(made.unwrap().success());
        let pipe = path("pipe");
        let reader = std::thread::spawn(move || std::fs::read_to_string(pipe).unwrap());
        fill(&path("pipe"), "through").unwrap();
        assert_eq!(reader.join().unwrap(), "through");
        assert!(std::fs::metadata(path("pipe"))
            .unwrap()
            .file_type()
            .is_fifo());

        std::fs::write(path("locked/there"), "a longer old text").unwrap();
        symlink("../beyond", path("locked/link")).unwrap();
        mode("locked", 0o555);
        // The superuser is not held by a mode.
        if File::create(path("locked/new")).is_err() {
            fill(&path("locked/there"), "filled").unwrap();
            assert_eq!(read("locked/there"), "filled");
            fill(&path("locked/link"), "beyond").unwrap();
            assert_eq!(read("beyond"), "beyond");
            assert!(fill(&path("locked/new"), "refused").is_err());
            mode("group", 0o440);
            assert!(Scratch::create(&path("group")).is_err());
        }
        mode("locked", 0o755);
        let mut left = std::fs::read_dir(&dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name());
        assert!(left.all(|name| !name.to_string_lossy().contains("partial")));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
