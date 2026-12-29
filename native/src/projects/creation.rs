//! A lost reply may follow a successful commit. Keep only a request ID on disk.
use super::*;
use std::{fs, io, path::Path};

fn lock(root: &Path) -> io::Result<fs::File> {
    fs::create_dir_all(root)?;
    if !fs::symlink_metadata(root)?.is_dir() {
        return Err(io::Error::other("Expected a receipt directory"));
    }
    let handle = fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(false)
        .open(root.join(".lock"))?;
    handle.try_lock()?;
    Ok(handle)
}
fn existing(path: &Path) -> io::Result<Option<String>> {
    match fs::symlink_metadata(path) {
        Ok(m) if m.is_file() && m.len() == 32 => {
            let id = fs::read_to_string(path)?;
            if id
                .bytes()
                .all(|c| c.is_ascii_hexdigit() && !c.is_ascii_uppercase())
            {
                return Ok(Some(id));
            }
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e),
        _ => {}
    }
    Err(io::Error::other("Invalid pending import receipt"))
}

#[derive(Debug, PartialEq)]
pub(super) struct Receipt {
    path: std::path::PathBuf,
    id: String,
}

impl Receipt {
    // Another window can already have acknowledged and reused this path.
    pub(super) fn acknowledge(&self) -> std::io::Result<()> {
        let root = self
            .path
            .parent()
            .ok_or_else(|| io::Error::other("Missing receipt directory"))?;
        let _lock = lock(root)?;
        if existing(&self.path)?.as_ref() == Some(&self.id) {
            fs::remove_file(&self.path)?;
            #[cfg(unix)]
            fs::File::open(root)?.sync_all()?;
        }
        Ok(())
    }
}

pub(super) fn begin(job: &mut J) -> Result<Option<Receipt>, String> {
    if !matches!(
        val(&job["op"]),
        "create" | "practice" | "duplicate" | "unpack"
    ) {
        return Ok(None);
    }
    if job["op"] != "duplicate" {
        let fields = job.as_object_mut().ok_or("Invalid project operation")?;
        fields.remove("project");
        fields.remove("rev");
    }
    let root = appearance::setting()
        .and_then(|p| Some(p.parent()?.parent()?.join("Pending imports")))
        .ok_or("Local project folder unavailable")?;
    reserve(job, &root).map(Some).map_err(|_| {
        "Could not confirm the import receipt. Refresh My Projects before retrying.".into()
    })
}

fn reserve(job: &mut J, root: &std::path::Path) -> std::io::Result<Receipt> {
    use std::time::{SystemTime, UNIX_EPOCH};
    let path = root.join(document::source_hash(&job.to_string()));
    let _lock = lock(root)?;
    let token = match existing(&path)? {
        Some(id) => id,
        None => {
            let t = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map_err(io::Error::other)?;
            let id = document::source_hash(&format!("{}:{}", t.as_nanos(), std::process::id()))
                [..32]
                .to_owned();
            // The shared lock covers both lookup and publication. A crash can
            // leave a temporary file but never a half-written request ID.
            recovery::atomic(&path, id.as_bytes())?;
            id
        }
    };
    job["operationId"] = token.clone().into();
    Ok(Receipt { path, id: token })
}

#[test]
fn equivalent_retry_reuses_id_until_acknowledged() {
    let dir = std::env::temp_dir().join(format!("oxiranyl-create-{}", std::process::id()));
    let mut a = json!({"op":"unpack","text":"invented"});
    let mut b = a.clone();
    let mut c = a.clone();
    let file = reserve(&mut a, &dir).unwrap();
    assert_eq!(file, reserve(&mut b, &dir).unwrap());
    assert_eq!(a, b);
    let guard = lock(&dir).unwrap();
    assert!(file.acknowledge().is_err());
    assert!(reserve(&mut c, &dir).is_err());
    drop(guard);
    file.acknowledge().unwrap();
    let newer = reserve(&mut c, &dir).unwrap();
    assert_ne!(a, c);
    file.acknowledge().unwrap();
    newer.acknowledge().unwrap();
    fs::remove_file(dir.join(".lock")).unwrap();
    fs::remove_dir(dir).unwrap();
}
