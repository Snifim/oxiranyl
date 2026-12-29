use super::*;
use std::path::Path;

const HEADER:&str="origin,experiment,material,form,target,cell,protocol,apical_ph,basal_ph,arm,qc,dose,dose_unit,replicate,direction,papp,unit";

pub(crate) fn read_assay(path: &Path) -> Result<String, String> {
    if !path
        .extension()
        .is_some_and(|x| x.eq_ignore_ascii_case("csv"))
        || !path.symlink_metadata().is_ok_and(|m| m.is_file())
    {
        return Err("Choose a regular CSV file.".into());
    }
    crate::jobs::read_text_file(path, LIMIT as u64).map(|(_, text)| text)
}

fn id(s: &str) -> bool {
    (1..=20).contains(&s.len())
        && s.as_bytes()[0].is_ascii_alphanumeric()
        && s.bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_-.".contains(&c))
        && !matches!(
            s.to_ascii_lowercase().as_str(),
            "na" | "n.a."
                | "none"
                | "null"
                | "missing"
                | "unknown"
                | "unspecified"
                | "unk"
                | "tbd"
                | "nd"
                | "nan"
        )
}

// Restricted CSV dialect. No legal field contains a comma, quote or newline.
// Permit whole-field double quoting from spreadsheet exporters.
fn fields(s: &str, line: usize) -> Result<[&str; 17], Issue> {
    let err = || Issue {
        line,
        reason: "Expected 17 fields. Check commas, quotes and line breaks against the template.",
    };
    let mut fields = [""; 17];
    let mut parts = s.split(',');
    for field in &mut fields {
        let raw = parts.next().ok_or_else(err)?;
        let value = raw
            .strip_prefix('"')
            .and_then(|s| s.strip_suffix('"'))
            .unwrap_or(raw);
        if value.contains('"') || value.trim() != value || value.chars().any(char::is_control) {
            return Err(err());
        }
        *field = value;
    }
    if parts.next().is_some() {
        return Err(err());
    }
    Ok(fields)
}

struct Record {
    conditions: Conditions,
    direction: usize,
    value: i64,
}

fn record(f: [&str; 17]) -> Result<Record, &'static str> {
    let [origin, _, material, form, target, cell, protocol, apical, basal, arm, qc, dose, dose_unit, replicate, direction, value, unit] =
        f;
    for (value, error) in [
        (origin, "Supply a known origin ID."),
        (material, "Supply a material ID."),
        (form, "Supply the tested form."),
        (cell, "Supply the cell background."),
        (protocol, "Supply the protocol ID."),
        (replicate, "Supply a paired replicate ID."),
    ] {
        if !id(value) {
            return Err(error);
        }
    }
    let target = match target {
        "human-Pgp" => "Human P-gp",
        "human-BCRP" => "Human BCRP",
        _ => return Err("Expected human-Pgp or human-BCRP."),
    };
    let ph = |s: &str| {
        number(s)
            .filter(|v| *v <= 14 * SCALE)
            .ok_or("Specify pH above 0 and at most 14 for both chambers.")
    };
    if arm != "raw" {
        return Err("Only raw uninhibited arms are supported.");
    }
    if qc != "pass" {
        return Err("Control and recovery checks must be declared pass.");
    }
    let dose_nm = number(dose).ok_or("Expected a positive exact dose.")?
        * match dose_unit {
            "nM" => 1,
            "uM" | "µM" | "μM" => 1000,
            _ => return Err("Use nM or uM for final concentration."),
        };
    let direction = match direction {
        "AB" => 0,
        "BA" => 1,
        _ => return Err("Direction must be AB or BA."),
    };
    let value = number(value)
        .ok_or("Papp must be exact and positive. Exclude censored and log values.")?
        * match unit {
            "10^-6 cm/s" => 10,
            "nm/s" => 1,
            _ => return Err("Use nm/s or 10^-6 cm/s for Papp."),
        };
    Ok(Record {
        conditions: Conditions {
            origin: origin.into(),
            material: material.into(),
            form: form.into(),
            target,
            cell: cell.into(),
            protocol: protocol.into(),
            apical: ph(apical)?,
            basal: ph(basal)?,
            dose_nm,
        },
        direction,
        value,
    })
}

#[derive(Default)]
struct Group<'a> {
    first: usize,
    lines: Vec<usize>,
    conditions: Option<Conditions>,
    pairs: BTreeMap<&'a str, [Option<Arm>; 2]>,
    issues: Vec<Issue>,
}

impl<'a> Group<'a> {
    fn push(&mut self, fields: [&'a str; 17], line: usize) {
        let row = match record(fields) {
            Ok(r) => r,
            Err(reason) => {
                self.issues.push(Issue { line, reason });
                return;
            }
        };
        if self
            .conditions
            .as_ref()
            .is_some_and(|c| *c != row.conditions)
        {
            self.issues.push(Issue {
                line,
                reason: "Experiment ID reused with conflicting origin or assay conditions.",
            });
        } else {
            self.conditions = Some(row.conditions);
        }
        let slot = &mut self.pairs.entry(fields[13]).or_default()[row.direction];
        if slot.is_some() {
            self.issues.push(Issue {
                line,
                reason: "Duplicate experiment, replicate and direction. Check for reused data.",
            });
        } else {
            *slot = Some(Arm {
                line,
                value: row.value,
            });
        }
    }

    fn finish(mut self, label: &str) -> Result<Run, Vec<Issue>> {
        let mut observations = Vec::new();
        for (key, pair) in self.pairs {
            match pair {
                [Some(ab), Some(ba)] => observations.push(Observation {
                    label: key.into(),
                    ab,
                    ba,
                }),
                [Some(a), None] => self.issues.push(Issue {
                    line: a.line,
                    reason: "Missing BA for this replicate.",
                }),
                [None, Some(b)] => self.issues.push(Issue {
                    line: b.line,
                    reason: "Missing AB for this replicate.",
                }),
                [None, None] => unreachable!("only created when recording a direction"),
            }
        }
        if !self.issues.is_empty() {
            return Err(self.issues);
        }
        let spread = Spread::from_pairs(&observations);
        Ok(Run {
            label: label.into(),
            first: self.first,
            conditions: self.conditions.expect("nonempty group"),
            observations,
            spread,
        })
    }
}

pub(super) fn parse(text: &str) -> Result<Review, Issue> {
    if text.len() > LIMIT {
        return Err(Issue {
            line: 0,
            reason: "The CSV exceeds 128 KiB.",
        });
    }
    let mut lines = text.strip_prefix('\u{feff}').unwrap_or(text).lines();
    if fields(lines.next().unwrap_or(""), 1)?.join(",") != HEADER {
        return Err(Issue {
            line: 1,
            reason: "Column names or order differ from the worksheet template.",
        });
    }
    let mut groups = BTreeMap::new();
    let mut rows = 0;
    for (index, s) in lines.enumerate() {
        let line = index + 2;
        if index >= 512 {
            return Err(Issue {
                line,
                reason: "Maximum 512 observation rows.",
            });
        }
        let f = fields(s, line)?;
        if !id(f[1]) {
            return Err(Issue {
                line,
                reason: "Missing or invalid experiment ID. Cannot group this file.",
            });
        }
        let group = groups.entry(f[1]).or_insert_with(|| Group {
            first: line,
            ..Default::default()
        });
        group.lines.push(line);
        group.push(f, line);
        rows += 1;
    }
    if rows == 0 {
        return Err(Issue {
            line: 1,
            reason: "Add directional observations below the header.",
        });
    }
    let mut runs = Vec::new();
    let mut issues = Vec::new();
    let count = groups.len();
    let mut excluded_lines = Vec::new();
    for (name, mut group) in groups {
        let lines = std::mem::take(&mut group.lines);
        match group.finish(name) {
            Ok(run) => runs.push(run),
            Err(errors) => {
                issues.extend(errors);
                excluded_lines.push(lines);
            }
        }
    }
    excluded_lines.sort_by_key(|lines| lines[0]);
    issues.sort_by_key(|i| i.line);
    runs.sort_by_key(|run| run.first);
    Ok(Review {
        #[cfg(target_os = "macos")]
        sha256: Some(crate::document::source_hash(text)),
        #[cfg(not(target_os = "macos"))]
        sha256: None,
        bytes: text.len(),
        rows,
        excluded: count - runs.len(),
        excluded_lines,
        issues,
        runs,
        selected: [0, 1],
    })
}
