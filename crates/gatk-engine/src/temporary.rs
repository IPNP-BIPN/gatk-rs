//! The names of a run's temporary files and directories.

use std::io;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

/// What `make` makes in `directory`, under a name of its own. One that is taken is passed over: a
/// killed run left it, or a run beside this one has it, whose process id is this one's in its own
/// container. `make` must refuse a name that is taken.
pub fn make_in<T>(
    directory: &Path,
    prefix: &str,
    suffix: &str,
    make: impl Fn(&Path) -> io::Result<T>,
) -> io::Result<(PathBuf, T)> {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    loop {
        let next = NEXT.fetch_add(1, Ordering::Relaxed);
        let path = directory.join(format!("{prefix}{}.{next}{suffix}", std::process::id()));
        match make(&path) {
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {}
            made => return made.map(|made| (path, made)),
        }
    }
}
