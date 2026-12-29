//! Session-only directional transport worksheet. No predictor or project dependency.
use super::*;
use std::collections::BTreeMap;
mod display;
mod input;
#[cfg(test)]
mod tests;
pub(crate) use input::read_assay;

const EXAMPLE: &str = include_str!("../../../../../examples/assays/directional.csv");
const LIMIT: usize = 128 * 1024;
const RULE: &str =
    "Raw ER = B→A / A→B per declared pair. Values are rounded for display. The practice split at 2.5 uses exact inputs.";
const CAUTION: &str = "Within-experiment spread only. Different IDs cannot prove independent replication or brain penetration.";

#[derive(Debug, PartialEq, Eq)]
struct Conditions {
    origin: String,
    material: String,
    form: String,
    target: &'static str,
    cell: String,
    protocol: String,
    apical: i64,
    basal: i64,
    dose_nm: i64,
}

#[derive(Debug, Serialize)]
struct Issue {
    line: usize,
    reason: &'static str,
}

#[derive(Clone, Copy, Debug)]
struct Arm {
    line: usize,
    // Fixed-point millionths of a nm/s, up to 10^16. Products fit in i128.
    value: i64,
}

#[derive(Debug)]
struct Observation {
    label: String,
    ab: Arm,
    ba: Arm,
}

impl Observation {
    fn ratio(&self) -> f64 {
        self.ba.value as f64 / self.ab.value as f64
    }
    fn band(&self) -> &'static str {
        if self.ba.value * 2 >= self.ab.value * 5 {
            "≥ 2.5"
        } else {
            "< 2.5"
        }
    }
    fn delta(&self, other: &Self) -> f64 {
        let (a, b, c, d) = (
            self.ba.value as i128,
            self.ab.value as i128,
            other.ba.value as i128,
            other.ab.value as i128,
        );
        (a * d - b * c) as f64 / (b * d) as f64
    }
}

// Keep the seventh decimal when converting a nm/s value into 10^-6 cm/s.
fn papp(n: i64) -> String {
    let s = format!("{}.{:07}", n / (10 * SCALE), n % (10 * SCALE));
    s.trim_end_matches('0').trim_end_matches('.').to_owned()
}

#[derive(Debug, Serialize)]
struct Spread {
    pairs: usize,
    mean: f64,
    min: f64,
    max: f64,
    sample_sd: Option<f64>,
}

impl Spread {
    fn from_pairs(rows: &[Observation]) -> Self {
        let n = rows.len();
        debug_assert!(n > 0);
        let sum: f64 = rows.iter().map(Observation::ratio).sum();
        // Pairwise variance identity avoids subtracting almost-equal rounded ratios.
        // There can be at most 256 pairs across the entire worksheet.
        let sample_sd = (n > 1).then(|| {
            let mut squares = 0.;
            for (i, r) in rows.iter().enumerate() {
                for earlier in &rows[..i] {
                    squares += r.delta(earlier).powi(2);
                }
            }
            (squares / (n * (n - 1)) as f64).sqrt()
        });
        Self {
            pairs: n,
            mean: sum / n as f64,
            min: rows
                .iter()
                .map(Observation::ratio)
                .fold(f64::INFINITY, f64::min),
            max: rows.iter().map(Observation::ratio).fold(0., f64::max),
            sample_sd,
        }
    }
}

#[derive(Debug)]
struct Run {
    label: String,
    first: usize,
    conditions: Conditions,
    observations: Vec<Observation>,
    spread: Spread,
}

impl Run {
    // A complete multiset match survives row reordering, relabeling and unit changes.
    // Rounded values can coincide. Ask for a source check without alleging duplication.
    fn signature(&self) -> Vec<(i64, i64)> {
        let mut pairs: Vec<_> = self
            .observations
            .iter()
            .map(|o| (o.ab.value, o.ba.value))
            .collect();
        pairs.sort_unstable();
        pairs
    }

    // Mean(B) - mean(A) is the mean of all B_i - A_j. This is a
    // numerical identity only, with no assumption of paired experiments.
    // Accumulate the signed deltas with Neumaier compensation.
    fn mean_difference(&self, baseline: &Self) -> f64 {
        let (mut sum, mut correction) = (0_f64, 0_f64);
        for b in &self.observations {
            for a in &baseline.observations {
                let x = b.delta(a);
                let next = sum + x;
                correction += if sum.abs() >= x.abs() {
                    (sum - next) + x
                } else {
                    (x - next) + sum
                };
                sum = next;
            }
        }
        (sum + correction) / (self.observations.len() * baseline.observations.len()) as f64
    }

    fn differences(&self, other: &Self) -> Vec<&'static str> {
        let (a, b) = (&self.conditions, &other.conditions);
        let mut issues = Vec::new();
        for (fail, reason) in [
            (self.first == other.first, "Same experiment selected"),
            (
                a.origin.eq_ignore_ascii_case(&b.origin),
                "Shared experimental origin",
            ),
            (a.material != b.material, "Different material"),
            (a.form != b.form, "Different tested form"),
            (a.target != b.target, "Different transporter"),
            (a.cell != b.cell, "Different cell background"),
            (a.protocol != b.protocol, "Different protocol"),
            (a.apical != b.apical || a.basal != b.basal, "Different pH"),
            (a.dose_nm != b.dose_nm, "Different final concentration"),
        ] {
            if fail {
                issues.push(reason);
            }
        }
        if issues.is_empty() && self.signature() == other.signature() {
            issues.push("Identical directional values. Check for reuse or rounding.");
        }
        issues
    }
    fn report(&self) -> J {
        let c = &self.conditions;
        json!({"firstLine":self.first,"target":c.target,"apicalPH":decimal(c.apical),
        "basalPH":decimal(c.basal),"doseNM":decimal(c.dose_nm),"rawArm":true,"qcDeclaredPass":true,
        "withinExperiment":self.spread,
        "pairs":self.observations.iter().map(|p|json!({
            "abLine":p.ab.line,"baLine":p.ba.line,"ab":papp(p.ab.value),"ba":papp(p.ba.value),
            "effluxRatio":p.ratio(),"practiceBand":p.band()
        })).collect::<Vec<_>>()})
    }
}

#[derive(Debug)]
struct Review {
    sha256: Option<String>,
    bytes: usize,
    rows: usize,
    excluded: usize,
    excluded_lines: Vec<Vec<usize>>,
    issues: Vec<Issue>,
    runs: Vec<Run>,
    selected: [usize; 2],
}

impl Review {
    fn pair(&self) -> Option<(&Run, &Run, Vec<&'static str>)> {
        if self.runs.len() < 2 {
            return None;
        }
        let [a, b] = self.selected;
        let (left, right) = (&self.runs[a], &self.runs[b]);
        Some((left, right, left.differences(right)))
    }

    fn report(&self) -> J {
        let comparison=self.pair().map(|(a,b,reasons)| {
            json!({"firstLines":[a.first,b.first],"matchedAsDeclared":reasons.is_empty(),
                  "reasons":reasons,"differenceMeanER_BMinusA":reasons.is_empty().then(|| b.mean_difference(a))})
        });
        json!({"schema":"oxiranyl-directional-assays/2","sourceSHA256":self.sha256,"sourceBytes":self.bytes,"inputRows":self.rows,
            "usableExperiments":self.runs.len(),"excludedExperiments":self.excluded,
            "excludedExperimentLines":self.excluded_lines, "issues":self.issues,"comparison":comparison,"pappUnit":"10^-6 cm/s",
            "runs":self.runs.iter().map(Run::report).collect::<Vec<_>>(),
            "scope":"Public or invented inputs. Keep the CSV separately to resolve line numbers and verify protocol, form, origin, cell background, pairing and controls.",
            "rule":RULE,"uncertainty":CAUTION,"independentValidation":false,"trainingAdmissions":0})
    }
}

#[derive(Default)]
pub(super) struct Sheet {
    state: Option<Result<Review, Issue>>,
    notice: String,
    expanded: std::collections::BTreeSet<usize>,
}

impl Review {
    fn check(&self, text: &str) -> &'static str {
        let Some(hash) = &self.sha256 else {
            return "Unverified · source hashing unavailable.";
        };
        let Ok(mut report) = serde_json::from_str::<J>(text) else {
            return "Unverified · unreadable worksheet report.";
        };
        if report["schema"] != "oxiranyl-directional-assays/2"
            || !report["sourceSHA256"].is_string()
        {
            return "Unverified · use a worksheet export with a CSV digest.";
        }
        if report["sourceSHA256"] != *hash || report["sourceBytes"] != self.bytes {
            return "Source differs · check the exact CSV, including line endings.";
        }
        // Accept only native serialized exports. A second copy of a field in the
        // supplied JSON must not be silently overwritten by the parser.
        if serde_json::to_vec_pretty(&report).ok().as_deref() != Some(text.as_bytes()) {
            return "Unverified · choose the original, unmodified JSON export.";
        }
        let stamp = &report["exportedBy"];
        let present = |k: &str| stamp[k].as_str().is_some_and(|s| !s.trim().is_empty());
        if !["application", "build", "buildDateUTC", "gitCommit"]
            .iter()
            .all(|k| present(k))
            || !stamp["dirty"].is_boolean()
        {
            return "Unverified · exporter metadata missing or malformed.";
        }
        report.as_object_mut().unwrap().remove("exportedBy");
        if report == self.report() {
            "CSV and current results match · exporter identity and experimental validity are unchecked."
        } else {
            "CSV matches · selected experiments or reported results differ."
        }
    }
}

impl Sheet {
    pub(super) fn check_report(&mut self, data: Result<String, String>) {
        let Some(Ok(review)) = &self.state else {
            return;
        };
        self.notice = match data {
            Ok(text) => review.check(&text),
            Err(_) => "Unverified · choose a local worksheet JSON up to 2 MB.",
        }
        .into();
    }

    pub(super) fn import(&mut self, data: Result<String, String>) {
        self.notice.clear();
        self.expanded.clear();
        self.state=Some(match data {
            Ok(text)=>input::parse(&text),
            Err(_)=>Err(Issue{line:0,reason:"Choose a local UTF-8 CSV up to 128 KiB. Links and unreadable files are excluded."})
        });
    }
}
