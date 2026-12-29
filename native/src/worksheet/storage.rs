use super::*;
use std::collections::HashSet;
const SCHEMA: &str = "oxiranyl-worksheet/1";
pub(super) const MAX_BYTES: u64 = 16 * 1024 * 1024;

#[derive(Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Book {
    schema: String,
    pub(super) active: usize,
    pub(super) steps: Vec<Step>,
}
impl Default for Book {
    fn default() -> Self {
        Self {
            schema: SCHEMA.into(),
            active: 0,
            steps: vec![Step::empty()],
        }
    }
}

// The old snapshot used zero as a placeholder for every missing quantity.
// Keep the legacy inputs in history, requiring explicit review of the role.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LegacyRow {
    name: String,
    form: usize,
    mw: f64,
    eq: f64,
    purity: f64,
    extra: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Legacy {
    scale: f64,
    rows: Vec<LegacyRow>,
}
#[derive(Deserialize)]
#[serde(untagged)]
enum Saved {
    Current(Book),
    Legacy(Legacy),
}
impl<'de> Deserialize<'de> for BookOrLegacy {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let book = match Saved::deserialize(d)? {
            Saved::Current(b) => b,
            Saved::Legacy(old) => {
                let mut step = Step {
                    scale: old.scale.to_string(),
                    ..Default::default()
                };
                step.history.push(
                    "Migrated from 0.8.3. Review roles, purity and zero placeholders.".into(),
                );
                for r in old.rows {
                    let Some(form) = [Form::Solid, Form::Liquid, Form::Stock, Form::Unknown]
                        .get(r.form)
                        .copied()
                    else {
                        return Err(serde::de::Error::custom("Invalid legacy form"));
                    };
                    step.add();
                    let row = step.rows.last_mut().unwrap();
                    row.name = r.name;
                    row.form = form;
                    row.role = if r.form == 3 {
                        Role::Product
                    } else {
                        Role::Unassigned
                    };
                    let nonzero = |x: f64| text((x != 0.).then_some(x));
                    row.mw = nonzero(r.mw);
                    row.eq = nonzero(r.eq);
                    row.purity = nonzero(r.purity);
                    step.history.push(format!(
                        "#{} legacy form {} · MW {} · eq {} · purity {} · extra {}",
                        row.id, r.form, r.mw, r.eq, r.purity, r.extra
                    ));
                    match r.form {
                        1 => row.density = nonzero(r.extra),
                        2 => row.stock = nonzero(r.extra),
                        3 => row.isolated = nonzero(r.extra),
                        _ => (),
                    }
                }
                Book {
                    steps: vec![step],
                    ..Default::default()
                }
            }
        };
        if !book.valid() {
            return Err(serde::de::Error::custom("Invalid worksheet"));
        }
        Ok(Self(book))
    }
}
struct BookOrLegacy(Book);
pub(super) fn read<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Book, D::Error> {
    Ok(BookOrLegacy::deserialize(d)?.0)
}

fn raw(j: &J) -> String {
    j.as_str().unwrap_or_default().to_owned()
}

impl Step {
    fn imported(data: &J, i: usize) -> Result<Self, &'static str> {
        let step = &data["steps"][i];
        let source = Source {
            sha256: raw(&data["sha256"]),
            rdkit: raw(&data["rdkit"]),
            step: i + 1,
            source_id: raw(&step["sourceId"]),
            balanced: step["balanced"] == true,
            warnings: list(&data["warnings"]).iter().map(raw).collect(),
            notes: serde_json::from_value(J::Array(list(&step["notes"]).to_vec()))
                .map_err(|_| "Check annotations")?,
        };
        let mut out = Self {
            source: Some(source),
            ..Default::default()
        };
        for j in list(&step["rows"]) {
            let origin = Origin {
                name: raw(&j["name"]),
                formula: raw(&j["formula"]),
                smiles: raw(&j["smiles"]),
                role: raw(&j["role"]),
                mw: j["mw"].as_f64().ok_or("Missing molecular weight")?,
                ratio: j["equiv"].as_f64(),
                review: j["review"] == true,
                svg: raw(&j["svg"]).into(),
                record: raw(&j["record"]),
            };
            let role = match origin.role.as_str() {
                "product" => Role::Product,
                "reactant" => Role::Reactant,
                "agent" => Role::Agent,
                "unassigned" => Role::Unassigned,
                _ => return Err("Check participant roles"),
            };
            out.next_id += 1;
            out.rows.push(Row {
                id: out.next_id,
                name: origin.name.clone(),
                role,
                mw: mass_text(origin.mw),
                ratio: text(origin.ratio),
                origin: Some(origin),
                ..Default::default()
            });
        }
        if out.rows.is_empty() {
            return Err("No participants");
        }
        Ok(out)
    }

    // Keep previous and replacement values with the stable participant ID.
    pub(super) fn record(&mut self, before: &Self) {
        if self == before {
            return;
        }
        let mut structural = self.desired != before.desired || self.rows.len() != before.rows.len();
        self.revision += 1;
        let mut changes = vec![];
        for (key, old, new) in [
            (
                "reference",
                format!("{:?}", before.reference),
                format!("{:?}", self.reference),
            ),
            (
                "desired",
                format!("{:?}", before.desired),
                format!("{:?}", self.desired),
            ),
            ("scale", before.scale.clone(), self.scale.clone()),
            (
                "reconcile",
                before.reconcile.to_string(),
                self.reconcile.to_string(),
            ),
        ] {
            if old != new {
                changes.push(format!("{key} {old} → {new}"));
            }
        }
        for row in &self.rows {
            if let Some(old) = before.row(Some(row.id)) {
                if row == old {
                    continue;
                }
                structural |= row.role != old.role
                    || row.ratio != old.ratio
                    || row.mw != old.mw
                    || row.name != old.name
                    || row.basis != old.basis
                    || row.form != old.form;
                let prev = serde_json::to_value(old).unwrap();
                let now = serde_json::to_value(row).unwrap();
                for (k, v) in now.as_object().unwrap() {
                    if prev[k] != *v {
                        changes.push(format!("#{} {k} {} → {v}", row.id, prev[k]));
                    }
                }
            } else {
                changes.push(format!("Added {}", row.title()));
            }
        }
        for r in &before.rows {
            if self.row(Some(r.id)).is_none() {
                changes.push(format!("Removed {}", serde_json::to_string(r).unwrap()));
            }
        }
        if structural {
            self.reviewed = false;
        }
        if self.reviewed != before.reviewed {
            changes.push(format!("Equation reviewed · {}", self.reviewed));
        }
        for line in changes {
            self.history.push(format!("{} · {line}", self.revision));
        }
    }
}
impl Book {
    pub(super) fn valid(&self) -> bool {
        if self.schema != SCHEMA
            || self.active >= self.steps.len()
            || self.steps.len() > 64
            || self.steps.iter().map(|s| s.rows.len()).sum::<usize>() > 1000
        {
            return false;
        }
        for (i, s) in self.steps.iter().enumerate() {
            let mut ids = HashSet::new();
            if s.next_id > 1_000_000
                || s.revision > 1_000_000_000
                || s.scale.len() > 64
                || s.reference.is_some_and(|_| {
                    !s.row(s.reference)
                        .is_some_and(|r| r.role == Role::Reactant && positive(&r.eq) == Some(1.))
                })
                || s.desired
                    .is_some_and(|_| !s.row(s.desired).is_some_and(|r| r.role == Role::Product))
                || (s.reviewed && s.complete().is_err())
            {
                return false;
            }
            if let Some(src) = &s.source {
                if src.sha256.len() != 64
                    || !src.sha256.bytes().all(|c| c.is_ascii_hexdigit())
                    || src.step == 0
                    || src.step > 17
                    || src.rdkit.is_empty()
                    || src.notes.len() > 32
                {
                    return false;
                }
            }
            for r in &s.rows {
                if r.id == 0
                    || r.id > s.next_id
                    || !ids.insert(r.id)
                    || r.name.len() > 4096
                    || r.basis.len() > 4096
                    || [
                        &r.mw,
                        &r.eq,
                        &r.purity,
                        &r.stock,
                        &r.density,
                        &r.measured,
                        &r.isolated,
                        &r.ratio,
                    ]
                    .iter()
                    .any(|x| x.len() > 64)
                    || r.link.as_ref().is_some_and(|l| {
                        l.step >= i || r.role != Role::Reactant || r.unit != Unit::Mmol
                    })
                    || r.origin.as_ref().is_some_and(|o| {
                        s.source.is_none()
                            || o.record.is_empty()
                            || o.smiles.is_empty()
                            || o.formula.is_empty()
                            || o.mw <= 0.
                            || o.ratio.is_some_and(|v| v <= 0.)
                    })
                {
                    return false;
                }
            }
        }
        serde_json::to_vec(self).is_ok_and(|v| v.len() <= MAX_BYTES as usize)
    }
    pub(super) fn duplicate(&self, data: &J, i: usize) -> bool {
        let mut ids = list(&data["steps"][i]["rows"])
            .iter()
            .map(|r| (raw(&r["role"]), raw(&r["smiles"])))
            .collect::<Vec<_>>();
        ids.sort();
        self.steps.iter().any(|s| {
            let Some(src) = s.source.as_ref() else {
                return false;
            };
            if src.sha256 == data["sha256"] {
                return src.step == i + 1;
            }
            let mut current = s
                .rows
                .iter()
                .filter_map(|r| r.origin.as_ref())
                .map(|o| (o.role.clone(), o.smiles.clone()))
                .collect::<Vec<_>>();
            current.sort();
            current == ids
        })
    }
    pub(super) fn append(
        &mut self,
        data: &J,
        indices: &[usize],
        duplicate: bool,
    ) -> Result<(), &'static str> {
        let mut b = self.clone();
        if indices.is_empty() {
            return Err("No steps selected");
        }
        if b.steps == [Step::empty()] {
            b.steps.clear();
        }
        b.active = b.steps.len();
        for &i in indices {
            let s = Step::imported(data, i)?;
            if !duplicate && self.duplicate(data, i) {
                return Err("Matching participants or file already present. Confirm a separate copy to repeat this step.");
            }
            b.steps.push(s);
        }
        if !b.valid() {
            return Err("Check source identity or worksheet size. No steps added.");
        }
        *self = b;
        Ok(())
    }
    pub(super) fn available(&self, from: usize, to: usize, row: &Row) -> Option<(Link, f64)> {
        if from >= to || row.role != Role::Reactant {
            return None;
        }
        let s = self.steps.get(from)?;
        let p = s.row(s.desired)?;
        if !s.reviewed
            || p.origin.as_ref()?.review
            || row.origin.as_ref()?.review
            || p.origin.as_ref()?.smiles != row.origin.as_ref()?.smiles
            || p.mass()? != row.mass()?
            || p.basis != row.basis
        {
            return None;
        }
        let n = p.active_mass()? / p.mass()?;
        if !(1e-9..=1e9).contains(&n)
            || self.steps.iter().enumerate().any(|(i, step)| {
                step.rows.iter().any(|r| {
                    (i != to || r.id != row.id)
                        && r.link
                            .as_ref()
                            .is_some_and(|l| l.step == from && l.product == p.id)
                })
            })
        {
            return None;
        }
        Some((
            Link {
                step: from,
                product: p.id,
                revision: s.revision,
            },
            n,
        ))
    }
    pub(super) fn stale(&self, index: usize) -> Vec<u32> {
        let mut blocked = HashSet::new();
        for (i, s) in self.steps.iter().take(index + 1).enumerate() {
            let mut stale = vec![];
            for r in &s.rows {
                if let Some(l) = &r.link {
                    if blocked.contains(&l.step)
                        || !self
                            .available(l.step, i, r)
                            .is_some_and(|(src, n)| src == *l && value(&r.measured) == Some(n))
                    {
                        stale.push(r.id);
                    }
                }
            }
            if i == index {
                return stale;
            }
            if !stale.is_empty() {
                blocked.insert(i);
            }
        }
        vec![]
    }
    pub(super) fn csv(&self) -> String {
        fn cell(s: &str) -> String {
            let protect = if s.trim_start().starts_with(['=', '+', '-', '@']) {
                "'"
            } else {
                ""
            };
            format!("\"{protect}{}\"", s.replace('"', "\"\""))
        }
        let mut out=String::from("Name,Form,Scale (mmol/eq),Equiv,Molar mass (g/mol),Purity (%),Density (g/mL),Stock (mol/L),Amount (mmol),Mass to weigh (mg),Volume (mL),Theoretical (mg),Isolated (mg),Yield (%),Check,Role,Formula,SMILES,Input SHA256,Group,RDKit,Suggested equivalents,Step,Row,Source role,Record,Source step ID,Source MW,Reviewed coefficient,Mode,Reference,Desired,Limiting,Equation reviewed,Measured,Unit,Material basis,Assay basis,Intermediate source,History,Of planned theoretical mass (%),Identity review,Source warnings,Product denominator\r\n");
        for (i, s) in self.steps.iter().enumerate() {
            let calc = s.calculate(&self.stale(i));
            let manual = Source::default();
            for (r, a) in s.rows.iter().zip(calc.rows) {
                let src = s
                    .source
                    .as_ref()
                    .filter(|_| r.origin.is_some())
                    .unwrap_or(&manual);
                let o = r.origin.clone().unwrap_or_default();
                let prod = r.role.product();
                let stock = r.form == Form::Stock && !prod;
                let mut checks = a.checks;
                if let Some(reason) = calc.issue {
                    checks.push(reason);
                }
                let fields = vec![
                    r.name.clone(),
                    format!("{:?}", r.form),
                    s.scale.clone(),
                    if prod { String::new() } else { r.eq.clone() },
                    r.mw.clone(),
                    if stock {
                        String::new()
                    } else {
                        r.purity.clone()
                    },
                    if !prod && r.form == Form::Liquid {
                        r.density.clone()
                    } else {
                        String::new()
                    },
                    if stock {
                        r.stock.clone()
                    } else {
                        String::new()
                    },
                    text(a.mmol),
                    text(a.mg.filter(|_| !prod && !s.reconcile)),
                    text(a.ml),
                    text(a.mg.filter(|_| prod)),
                    if prod {
                        r.isolated.clone()
                    } else {
                        String::new()
                    },
                    text(a.yield_pct.filter(|_| s.reconcile)),
                    checks.join(" · "),
                    format!("{:?}", r.role),
                    o.formula,
                    o.smiles,
                    src.sha256.clone(),
                    if src.step > 0 {
                        src.step.to_string()
                    } else {
                        String::new()
                    },
                    src.rdkit.clone(),
                    text(o.ratio),
                    (i + 1).to_string(),
                    r.id.to_string(),
                    o.role,
                    o.record,
                    src.source_id.clone(),
                    text(r.origin.as_ref().map(|o| o.mw)),
                    if r.role.required() {
                        r.ratio.clone()
                    } else {
                        String::new()
                    },
                    if s.reconcile { "Reconcile" } else { "Plan" }.into(),
                    (s.reference == Some(r.id)).to_string(),
                    (s.desired == Some(r.id)).to_string(),
                    if calc.issue.is_some() || r.role != Role::Reactant {
                        String::new()
                    } else {
                        calc.limits.contains(&r.id).to_string()
                    },
                    s.reviewed.to_string(),
                    if prod {
                        String::new()
                    } else {
                        r.measured.clone()
                    },
                    if prod || r.measured.is_empty() {
                        String::new()
                    } else {
                        r.unit.name().into()
                    },
                    r.basis.clone(),
                    if prod {
                        "Isolated mass × assay % / 100"
                    } else if s.reconcile && matches!(r.unit, Unit::Mmol | Unit::Mol | Unit::Umol) {
                        "Active amount"
                    } else if stock {
                        "Active molarity"
                    } else {
                        "Mass fraction %"
                    }
                    .into(),
                    r.link
                        .as_ref()
                        .map(|l| {
                            format!("Step {} #{} revision {}", l.step + 1, l.product, l.revision)
                        })
                        .unwrap_or_default(),
                    if s.rows.first().is_some_and(|x| x.id == r.id) {
                        s.history.join("\n")
                    } else {
                        String::new()
                    },
                    text(a.yield_pct.filter(|_| !s.reconcile)),
                    if o.review { "Check identity and stereo" } else if r.origin.is_none() {
                        "Manual"
                    } else { "No source flag" }.into(),
                    src.warnings.join(" · "),
                    if !prod { "" } else if s.reconcile {
                        "Limiting reagent"
                    } else { "Planned theoretical mass" }.into(),
                ];
                out.push_str(&fields.iter().map(|s| cell(s)).collect::<Vec<_>>().join(","));
                out.push_str("\r\n");
            }
        }
        out
    }
}
