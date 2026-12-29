use super::*;
use std::sync::atomic::{AtomicU64, Ordering};

fn digest(v: &J) -> bool {
    v.as_str()
        .is_some_and(|s| s.len() == 64 && s.bytes().all(|b| b.is_ascii_hexdigit()))
}

#[cfg(target_os = "macos")]
pub(crate) fn source_hash(text: &str) -> String {
    extern "C" {
        fn CC_SHA256(data: *const u8, len: u32, out: *mut u8) -> *mut u8;
    }
    let mut bytes = [0u8; 32];
    // Both buffers live through this synchronous call. Receipts also hash
    // serialized project operations, which may be larger than an 8 MiB document.
    let len = u32::try_from(text.len()).expect("Bounded application input");
    unsafe {
        CC_SHA256(text.as_ptr(), len, bytes.as_mut_ptr());
    }
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn points(v: &J, n: usize) -> Option<Vec<glam::Vec3>> {
    let xyz = v.as_array()?;
    if !(1..=4096).contains(&n) || xyz.len() != n {
        return None;
    }
    xyz.iter()
        .map(|p| {
            let t = p.as_array()?;
            if t.len() != 3 || !t.iter().all(|x| x.as_f64().is_some_and(|v| v.abs() <= 1e6)) {
                return None;
            }
            Some(vec3(p))
        })
        .collect()
}

pub(super) fn preview(name: &str, text: &str, index: usize, info: &J) -> Option<Vec<Molecule>> {
    let id = &info["identity"];
    if id["record"] != index
        || id["suffix"] != study::suffix(name)
        || !digest(&id["sourceSHA256"])
        || !digest(&id["graphSHA256"])
        || text.len() > 8 * 1024 * 1024
    {
        return None;
    }
    #[cfg(target_os = "macos")]
    if id["sourceSHA256"] != source_hash(text) {
        return None;
    }
    let rows = info["records"].as_array()?;
    rows.get(index)?;
    let mut total = 0;
    rows.iter()
        .map(|r| {
            let atoms = r["atoms"].as_array()?;
            let n = atoms.len();
            total += n;
            if total > 32000
                || atoms.iter().any(|a| {
                    a.as_str().is_none_or(|s| {
                        s.is_empty() || s.len() > 3 || !s.bytes().all(|c| c.is_ascii_alphabetic())
                    })
                })
            {
                return None;
            }
            points(&r["xyz"], n)?;
            let labels = r["labels"].as_array()?;
            if labels.len() != n
                || labels.iter().any(|l| {
                    !l["charge"].is_i64() || !l["isotope"].is_u64() || !l["stereo"].is_string()
                })
            {
                return None;
            }
            let mut edges = std::collections::HashSet::new();
            for b in r["bonds"].as_array()? {
                let (i, j) = (b[0].as_u64()?, b[1].as_u64()?);
                if i == j
                    || i.max(j) >= n as u64
                    || !edges.insert((i.min(j), i.max(j)))
                    || b.as_array()?.len() != 5
                    || !matches!(b[2].as_f64()?, 1. | 1.5 | 2. | 3.)
                    || !b[3].is_string()
                    || !b[4].is_string()
                {
                    return None;
                }
            }
            let mut m = Molecule::from(r, &r["xyz"]);
            m.name = r["name"].as_str()?.into();
            Some(m)
        })
        .collect()
}

pub(super) struct Pending {
    pub request: u64,
    pub identity: J,
    pub source: String,
}
impl Pending {
    pub fn new(source: &str, identity: &J) -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        Self {
            request: NEXT.fetch_add(1, Ordering::Relaxed),
            identity: identity.clone(),
            source: source.into(),
        }
    }
    pub fn accept(
        &self,
        result: &J,
        source: &str,
        index: usize,
        info: &J,
        n: usize,
    ) -> Option<(Vec<glam::Vec3>, Vec<(usize, usize, String)>)> {
        if self.source != source
            || self.identity["record"] != index
            || self.identity != info["identity"]
            || result["identity"] != self.identity
            || result["request"] != self.request
            || result["method"] != "ETKDGv3"
            || result["rdkit"].as_str()?.trim().is_empty()
        {
            return None;
        }
        let coords = points(&result["xyz"], n)?;
        let labels = result["labels"].as_array()?;
        if result["checked"] != labels.len() || result["labels"] != info["expectedStereo"] {
            return None;
        }
        let mut seen = std::collections::HashSet::new();
        let mut stereo = Vec::new();
        for label in labels {
            let (i, j) = (
                usize::try_from(label[0].as_u64()?).ok()?,
                usize::try_from(label[1].as_u64()?).ok()?,
            );
            let code = label[2].as_str()?;
            if label.as_array()?.len() != 3 || i.max(j) >= n || !seen.insert((i.min(j), i.max(j))) {
                return None;
            }
            if i == j {
                if !matches!(code, "R" | "S" | "r" | "s") {
                    return None;
                }
            } else if !matches!(code, "E" | "Z")
                || !info["records"][index]["bonds"]
                    .as_array()?
                    .iter()
                    .any(|b| b[0] == i && b[1] == j && b[2].as_f64() == Some(2.))
            {
                return None;
            }
            stereo.push((i, j, code.to_string()));
        }
        Some((coords, stereo))
    }
}

#[test]
fn conformer_is_bound_to_exact_request_and_checked_before_display() {
    use serde_json::json;
    let mut info = json!({"identity":{"record":1,"graphSHA256":"a","sourceSHA256":"b"},"expectedStereo":[[0,0,"S"]]});
    let pending = Pending::new("input", &info["identity"]);
    let ok = json!({"request":pending.request,"identity":info["identity"],"method":"ETKDGv3","rdkit":"test","xyz":[[0,0,0],[1,0,0]],"labels":info["expectedStereo"],"checked":1});
    let accept = |r: &J| pending.accept(r, "input", 1, &info, 2).is_some();
    assert!(accept(&ok));
    assert!(pending.accept(&ok, "changed", 1, &info, 2).is_none());
    assert!(pending.accept(&ok, "input", 0, &info, 2).is_none());
    assert!(Pending::new("input", &info["identity"])
        .accept(&ok, "input", 1, &info, 2)
        .is_none());
    for (k, v) in [
        ("xyz", json!([[0, 1], [0, 1, 2]])),
        ("xyz", json!([[1e200, 0, 0], [1, 2, 3]])),
        ("xyz", json!([[null, 1, 1], [1, 2, 3]])),
        ("checked", json!(0)),
        ("labels", J::Null),
        ("labels", json!([[0, 0, "R"]])),
        ("method", json!("other")),
    ] {
        let mut bad = ok.clone();
        bad[k] = v;
        assert!(!accept(&bad));
    }
    for key in ["record", "sourceSHA256", "graphSHA256"] {
        let mut bad = ok.clone();
        bad["identity"][key] = json!("swap");
        assert!(!accept(&bad));
    }
    for labels in [
        json!([[2, 2, "S"]]),
        json!([[true, 0, "R"]]),
        json!([[0, 1, "E"]]),
        json!([[0, 0, "Z"]]),
        json!([[0, 0, "S"], [0, 0, "S"]]),
    ] {
        let mut bad = ok.clone();
        info["expectedStereo"] = labels.clone();
        bad["checked"] = json!(labels.as_array().unwrap().len());
        bad["labels"] = labels;
        assert!(pending.accept(&bad, "input", 1, &info, 2).is_none());
    }
}
