//! One isolated child, at most one outstanding request. No automatic replay.
use crate::{jobs, J};
use serde::Deserialize;
use std::{
    io::{BufRead, BufReader, Write},
    process::{Child, Stdio},
    sync::{
        atomic::{AtomicBool, AtomicU64, Ordering},
        mpsc::{self, Receiver, SyncSender},
        Arc, Mutex,
    },
    time::{Duration, Instant},
};
const LIMIT: u64 = 16 * 1024 * 1024;

#[derive(Deserialize)]
struct Reply {
    v: u8,
    sid: String,
    seq: u64,
    revision: String,
    data: J,
}
fn receive(line: &[u8], sid: &str, seq: u64, rev: &str) -> Result<J, String> {
    if line.len() as u64 > LIMIT || !line.ends_with(b"\n") {
        return Err("Worker stopped or oversized response.".into());
    }
    let val: J = serde_json::from_slice(line).map_err(|_| "Invalid response.")?;
    if let Some(err) = val["error"].as_str() {
        return Err(err.chars().take(180).collect());
    }
    let reply: Reply = serde_json::from_value(val).map_err(|_| "Incomplete response.")?;
    if reply.v != 1
        || reply.sid != sid
        || reply.seq != seq
        || reply.revision.len() != 64
        || (!rev.is_empty() && reply.revision != rev)
        || (rev.is_empty() && reply.data["revision"] != reply.revision)
    {
        return Err("Discarded stale or incompatible frame.".into());
    }
    Ok(reply.data)
}
#[derive(Default)]
struct ChildGuard {
    stop: AtomicBool,
    process: Mutex<Option<Child>>,
}
impl ChildGuard {
    fn close(&self) {
        self.stop.store(true, Ordering::SeqCst);
        if let Ok(mut slot) = self.process.lock() {
            if let Some(mut child) = slot.take() {
                let _ = child.kill();
                std::thread::spawn(move || {
                    let _ = child.wait();
                });
            }
        }
    }
}
impl Drop for ChildGuard {
    fn drop(&mut self) {
        self.close();
    }
}

pub struct Session {
    child: Arc<ChildGuard>,
    sid: String,
    seq: u64,
    tx: SyncSender<J>,
    rx: Receiver<Result<Vec<u8>, String>>,
    start: Option<Instant>,
    solvent: bool,
}
impl Drop for Session {
    fn drop(&mut self) {
        self.child.close();
    }
}
impl Session {
    pub fn new() -> Self {
        Self::launch(false)
    }
    pub fn solvent() -> Self {
        Self::launch(true)
    }
    fn launch(solvent: bool) -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        let sid = format!(
            "{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        );
        let (tx, input) = mpsc::sync_channel::<J>(1);
        let (output, rx) = mpsc::sync_channel(1);
        let child = Arc::new(ChildGuard::default());
        let guard = child.clone();
        std::thread::spawn(move || {
            let task = || -> Result<(), String> {
                use std::io::Read;
                let mut cmd = jobs::worker_command("study_motion", None)?;
                let flag = if solvent && std::env::args_os().any(|arg| arg == "--check-solvent" || arg == "--check-design") {
                    cmd.current_dir(
                        std::env::current_dir().map_err(|_| "Unavailable output directory.")?,
                    );
                    "--solvent-check"
                } else if solvent {
                    "--solvent"
                } else {
                    "--refinement"
                };
                let mut process = cmd
                    .arg(flag)
                    .stdin(Stdio::piped())
                    .stdout(Stdio::piped())
                    .stderr(Stdio::null())
                    .spawn()
                    .map_err(|_| "Unable to open refinement worker.")?;
                let mut writer = process.stdin.take().unwrap();
                let mut reader = BufReader::new(process.stdout.take().unwrap());
                *guard.process.lock().unwrap() = Some(process);
                if guard.stop.load(Ordering::SeqCst) {
                    return Ok(());
                }
                for request in input {
                    let mut bytes = serde_json::to_vec(&request).map_err(|_| "Invalid command.")?;
                    bytes.push(b'\n');
                    let cap=if solvent && request["op"]=="prepare" { 72*1024*1024 } else {LIMIT};
                    if bytes.len() as u64 > cap {
                        return Err("Command too large.".into());
                    }
                    writer
                        .write_all(&bytes)
                        .and_then(|_| writer.flush())
                        .map_err(|_| "Worker disconnected.")?;
                    let budget = if solvent { 120000 } else { 1600 };
                    for chunk in 0..=budget {
                        let mut line = Vec::new();
                        reader
                            .by_ref()
                            .take(LIMIT + 1)
                            .read_until(b'\n', &mut line)
                            .map_err(|_| "Worker failed.")?;
                        if line.is_empty() {
                            return Err("Worker closed. Reopen the example.".into());
                        }
                        let more = serde_json::from_slice::<J>(&line)
                            .map_err(|_| "Malformed worker packet.")?["more"]
                            == true;
                        if more && chunk == budget {
                            return Err("Worker exceeded preview budget.".into());
                        }
                        if output.send(Ok(line)).is_err() {
                            return Ok(());
                        }
                        if !more {
                            break;
                        }
                    }
                }
                Ok(())
            };
            if let Err(e) = task() {
                let _ = output.send(Err(e));
            }
            guard.close();
        });
        Self {
            child,
            sid,
            seq: 0,
            tx,
            rx,
            start: None,
            solvent,
        }
    }
    pub fn busy(&self) -> bool {
        self.start.is_some()
    }
    pub fn submit(&mut self, mut request: J) -> Result<(), String> {
        if self.busy() {
            return Err("Wait for the previous operation.".into());
        }
        self.seq += 1;
        request["v"] = 1.into();
        request["sid"] = self.sid.clone().into();
        request["seq"] = self.seq.into();
        self.tx
            .try_send(request)
            .map_err(|_| "Worker unavailable. Reopen the example.")?;
        self.start = Some(Instant::now());
        Ok(())
    }
    pub fn poll(&mut self, rev: &str) -> Option<Result<J, String>> {
        let elapsed = self.start?.elapsed();
        let result = if elapsed > Duration::from_secs(if self.solvent { 1800 } else { 120 }) {
            Err("Worker timed out. Last frame retained.".into())
        } else {
            match self.rx.try_recv() {
                Ok(Ok(bytes)) => receive(&bytes, &self.sid, self.seq, rev),
                Ok(Err(e)) => Err(e),
                Err(mpsc::TryRecvError::Empty) => return None,
                _ => Err("Worker unavailable. Reopen the example.".into()),
            }
        };
        if !matches!(&result,Ok(j) if j["preview"].is_object()) {
            self.start = None;
        } else if self.solvent {
            self.start = Some(Instant::now());
        }
        Some(result)
    }
}

#[test]
fn rejects_stale_messages_and_wrong_revision() {
    let hash = "a".repeat(64);
    let line = format!(
        "{}\n",
        serde_json::json!({"v":1,"seq":2,"sid":"abc","revision":hash,"data":{}})
    );
    let buf = line.as_bytes();
    assert!(receive(buf, "abc", 2, &hash).is_ok());
    for (s, n, r) in [
        ("old", 2, hash.as_str()),
        ("abc", 3, &hash),
        ("abc", 2, "other"),
    ] {
        assert!(receive(buf, s, n, r).is_err())
    }
    assert!(receive(&vec![0; LIMIT as usize + 1], "abc", 2, &hash).is_err());
}

#[test]
fn timeout_and_disconnected_worker_keep_the_previous_frame() {
    let (tx, _) = mpsc::sync_channel(1);
    let (out, rx) = mpsc::sync_channel(1);
    let child = Arc::new(ChildGuard::default());
    let mut session = Session {
        child: child.clone(),
        sid: "s".into(),
        seq: 1,
        tx,
        rx,
        solvent: false,
        start: Some(Instant::now() - Duration::from_secs(121)),
    };
    assert!(session.poll("").unwrap().unwrap_err().contains("timed out"));
    drop(out);
    session.start = Some(Instant::now());
    assert!(session.poll("").unwrap().is_err());
    drop(session);
    assert!(child.stop.load(Ordering::SeqCst));
}
