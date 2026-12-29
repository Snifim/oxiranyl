//! Reviewed worksheet. All calculation inputs are explicitly separated from
//! source suggestions. Empty text and invalid edits never become numeric zero.
use crate::mesh::list;
use serde::{Deserialize, Serialize};
use serde_json::Value as J;
mod panel;
mod storage;
#[cfg(test)]
mod tests;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
enum Role {
    #[default]
    Unassigned,
    Reactant,
    Agent,
    Catalyst,
    Solvent,
    Product,
    Byproduct,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
enum Form {
    #[default]
    Unknown,
    Solid,
    Liquid,
    Stock,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
enum Unit {
    #[default]
    Mmol,
    Umol,
    Mol,
    Mg,
    G,
    Ml,
    Ul,
}
impl Unit {
    const ALL: [Self; 7] = [
        Self::Mmol,
        Self::Umol,
        Self::Mol,
        Self::Mg,
        Self::G,
        Self::Ml,
        Self::Ul,
    ];
    fn name(self) -> &'static str {
        match self {
            Self::Mmol => "mmol",
            Self::Umol => "µmol",
            Self::Mol => "mol",
            Self::Mg => "mg",
            Self::G => "g",
            Self::Ml => "mL",
            Self::Ul => "µL",
        }
    }
}
impl Role {
    fn product(self) -> bool {
        matches!(self, Self::Product | Self::Byproduct)
    }
    fn required(self) -> bool {
        self == Self::Reactant || self.product()
    }
}
#[derive(Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Origin {
    role: String,
    name: String,
    formula: String,
    smiles: String,
    record: String,
    mw: f64,
    ratio: Option<f64>,
    review: bool,
    #[serde(skip)]
    svg: std::sync::Arc<str>,
}
#[derive(Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Link {
    step: usize,
    product: u32,
    revision: u64,
}

#[derive(Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Row {
    id: u32,
    name: String,
    role: Role,
    form: Form,
    mw: String,
    basis: String,
    ratio: String,
    eq: String,
    purity: String,
    density: String,
    stock: String,
    isolated: String,
    measured: String,
    unit: Unit,
    origin: Option<Origin>,
    link: Option<Link>,
}
#[derive(Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Candidate {
    value: String,
    unit: String,
}
#[derive(Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Note {
    r#ref: String,
    side: String,
    text: String,
    candidates: Vec<Candidate>,
}
#[derive(Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Source {
    sha256: String,
    step: usize,
    source_id: String,
    rdkit: String,
    balanced: bool,
    notes: Vec<Note>,
    warnings: Vec<String>,
}
#[derive(Default, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Step {
    source: Option<Source>,
    rows: Vec<Row>,
    scale: String,
    reference: Option<u32>,
    desired: Option<u32>,
    reconcile: bool,
    reviewed: bool,
    revision: u64,
    next_id: u32,
    history: Vec<String>,
}
fn value(s: &str) -> Option<f64> {
    s.trim()
        .parse::<f64>()
        .ok()
        .filter(|x| if *x == 0. {
            !s.split(['e','E']).next().unwrap_or("").bytes().any(|c| matches!(c,b'1'..=b'9'))
        } else { (1e-9..=1e9).contains(x) })
}
#[test]
fn underflow_is_not_an_observed_zero(){
    for s in ["1e-400","-1E-500","0.0001E-400"] {assert_eq!(value(s),None);}
    for s in ["0","0.000","0e-400"] {assert_eq!(value(s),Some(0.));}
}
fn positive(s: &str) -> Option<f64> {
    value(s).filter(|x| *x > 0.)
}
fn text(v: Option<f64>) -> String {
    v.map(|x| x.to_string()).unwrap_or_default()
}
// Hide binary noise on an imported mass while retaining the original in
// Origin and in calculations. A user override always takes precedence.
fn mass_text(x: f64) -> String {
    let s = format!("{x:.8}");
    s.trim_end_matches('0').trim_end_matches('.').to_owned()
}
fn display(v: Option<f64>) -> String {
    match v {
        Some(x) if x != 0. && !(0.0001..1e7).contains(&x) => format!("{x:.4e}"),
        Some(x) => format!("{x:.4}"),
        None => "—".into(),
    }
}
#[derive(Default)]
struct Amounts {
    mmol: Option<f64>,
    mg: Option<f64>,
    ml: Option<f64>,
    yield_pct: Option<f64>,
    checks: Vec<&'static str>,
}
impl Row {
    fn new(id: u32) -> Self {
        Self {
            id,
            role: Role::Reactant,
            ..Default::default()
        }
    }
    fn title(&self) -> String {
        format!(
            "#{} {}",
            self.id,
            if self.name.trim().is_empty() {
                "Unnamed"
            } else {
                self.name.trim()
            }
        )
    }
    fn mass(&self) -> Option<f64> {
        self.origin
            .as_ref()
            .filter(|o| self.mw == mass_text(o.mw))
            .map(|o| o.mw)
            .or_else(|| positive(&self.mw))
    }
    fn purity(&self) -> Option<f64> {
        positive(&self.purity).filter(|x| *x <= 100.)
    }
    fn active_mass(&self) -> Option<f64> {
        let mass = value(&self.isolated)?;
        if mass == 0. {
            Some(0.)
        } else {
            Some(mass * self.purity()? / 100.)
        }
    }
    fn observed(&self) -> Option<f64> {
        let n = value(&self.measured)?;
        match self.unit {
            Unit::Mmol => Some(n),
            Unit::Umol => Some(n / 1000.),
            Unit::Mol => Some(n * 1000.),
            Unit::Mg | Unit::G if matches!(self.form, Form::Solid | Form::Liquid) => {
                let mg = if self.unit == Unit::Mg { n } else { 1000. * n };
                Some(mg * self.purity()? / (100. * self.mass()?))
            }
            Unit::Ml | Unit::Ul => {
                let ml = if self.unit == Unit::Ml { n } else { n / 1000. };
                match self.form {
                    Form::Stock => Some(ml * positive(&self.stock)?),
                    Form::Liquid => Some(
                        ml * 1000. * positive(&self.density)? * self.purity()?
                            / (100. * self.mass()?),
                    ),
                    _ => None,
                }
            }
            _ => None,
        }
    }
    fn quantities(&self, mmol: Option<f64>, reconcile: bool) -> Amounts {
        let mut a = Amounts {
            mmol,
            ..Default::default()
        };
        if self.role == Role::Unassigned {
            a.checks.push("Assign a role");
            return a;
        }
        if self.role.product() {
            a.mg = mmol.zip(self.mass()).map(|(n, m)| n * m);
            if self.mass().is_none() {
                a.checks.push("Check product molar mass");
            }
            if !self.isolated.trim().is_empty() {
                if value(&self.isolated).is_none() {
                    a.checks.push("Check isolated mass");
                } else if self.active_mass().is_none() {
                    a.checks.push("Enter product assay above 0 and up to 100%");
                }
                a.yield_pct =
                    a.mg.filter(|x| *x > 0.)
                        .zip(self.active_mass())
                        .map(|(t, p)| 100. * p / t);
                if a.yield_pct.is_some_and(|p| p > 100. + 1e-10) {
                    a.checks.push(if reconcile {
                        "Check yield above 100%"
                    } else {
                        "Isolated amount exceeds planned theoretical mass"
                    });
                }
            }
        } else if reconcile {
            if mmol.is_none() && (self.role == Role::Reactant || !self.measured.is_empty()) {
                a.checks
                    .push("Check measured amount, unit and material details");
            }
            match self.unit {
                Unit::Mg => a.mg = value(&self.measured),
                Unit::G => a.mg = value(&self.measured).map(|x| 1000. * x),
                Unit::Ml => a.ml = value(&self.measured),
                Unit::Ul => a.ml = value(&self.measured).map(|x| x / 1000.),
                _ => (),
            }
        } else {
            if self.form == Form::Unknown {
                a.checks.push("Choose the material form");
            }
            if self.form == Form::Stock {
                a.ml = mmol.zip(positive(&self.stock)).map(|(n, c)| n / c);
                if positive(&self.stock).is_none() {
                    a.checks.push("Enter active molarity");
                }
            } else if self.form != Form::Unknown {
                if self.purity().is_none() {
                    a.checks.push("Enter purity above 0 and up to 100%");
                }
                if self.mass().is_none() {
                    a.checks.push("Check molar mass");
                }
                a.mg = mmol
                    .zip(self.mass())
                    .zip(self.purity())
                    .map(|((n, m), p)| n * m * 100. / p);
                if self.form == Form::Liquid {
                    a.ml =
                        a.mg.zip(positive(&self.density))
                            .map(|(m, d)| m / (d * 1000.));
                    if positive(&self.density).is_none() {
                        a.checks.push("Enter density");
                    }
                }
            }
        }
        a
    }
}
struct Results {
    rows: Vec<Amounts>,
    limits: Vec<u32>,
    issue: Option<&'static str>,
}

impl Step {
    fn empty() -> Self {
        let mut step = Self::default();
        step.add();
        step
    }
    fn add(&mut self) {
        self.next_id += 1;
        self.rows.push(Row::new(self.next_id));
    }
    fn row(&self, id: Option<u32>) -> Option<&Row> {
        self.rows.iter().find(|r| Some(r.id) == id)
    }
    fn choose_reference(&mut self, id: u32) {
        if self.reference == Some(id) {
            return;
        }
        if self.reference.is_some() {
            let Some(factor) = self.row(Some(id)).and_then(|r| positive(&r.eq)) else {
                return;
            };
            if let Some(n) = positive(&self.scale) {
                self.scale = (n * factor).to_string();
            }
            for r in &mut self.rows {
                if let Some(n) = positive(&r.eq) {
                    r.eq = (n / factor).to_string();
                }
            }
        }
        self.reference = Some(id);
        if let Some(r) = self.rows.iter_mut().find(|r| r.id == id) {
            r.eq = "1".into();
        }
    }
    fn fill(&mut self) {
        if let Some(c) = self.row(self.reference).and_then(|r| positive(&r.ratio)) {
            for r in &mut self.rows {
                if r.role == Role::Reactant && r.eq.trim().is_empty() {
                    r.eq = text(positive(&r.ratio).map(|v| v / c));
                }
            }
        }
    }
    fn complete(&self) -> Result<(), &'static str> {
        if self.rows.iter().any(|r| r.role == Role::Unassigned) {
            return Err("Assign all participant roles.");
        }
        if !self.rows.iter().any(|r| r.role == Role::Reactant) {
            return Err("Add a reactant.");
        }
        if !self
            .row(self.desired)
            .is_some_and(|r| r.role == Role::Product)
        {
            return Err("Select the desired product.");
        }
        if self
            .rows
            .iter()
            .any(|r| r.role.required() && positive(&r.ratio).is_none())
        {
            return Err("Check each equation coefficient, including byproducts.");
        }
        Ok(())
    }
    fn calculate(&self, stale: &[u32]) -> Results {
        let reference = self
            .row(self.reference)
            .filter(|r| r.role == Role::Reactant);
        let scale = reference.and_then(|_| positive(&self.scale));
        let mut rows: Vec<_> = self
            .rows
            .iter()
            .map(|r| {
                let invalid = stale.contains(&r.id);
                let amount = if r.role.product()
                    || r.role == Role::Unassigned
                    || (invalid && self.reconcile)
                {
                    None
                } else if self.reconcile {
                    r.observed()
                } else {
                    scale.zip(positive(&r.eq)).map(|(s, e)| s * e)
                };
                let mut a = r.quantities(amount, self.reconcile);
                if !self.reconcile && r.role == Role::Reactant && r.eq.is_empty() {
                    a.checks.push("Enter planned equivalents");
                }
                if invalid {
                    a.checks
                        .push("Source changed. Confirm or unlink the intermediate.");
                }
                if !self.reconcile
                    && !r.role.product()
                    && !r.eq.is_empty()
                    && positive(&r.eq).is_none()
                {
                    a.checks.push("Check planned equivalents");
                }
                a
            })
            .collect();
        let extent = (|| -> Result<f64, &'static str> {
            self.complete()?;
            if !self.reviewed {
                return Err("Confirm the equation and material identities before using results.");
            }
            if !self.reconcile && scale.is_none() {
                return Err("Choose a reference reactant and a positive scale.");
            }
            let mut min = f64::INFINITY;
            for (r, a) in self
                .rows
                .iter()
                .zip(&rows)
                .filter(|(r, _)| r.role == Role::Reactant)
            {
                let n = a.mmol.ok_or(if self.reconcile {
                    "Check measured amounts for every reactant."
                } else {
                    "Enter planned equivalents for every reactant."
                })?;
                min = min.min(n / positive(&r.ratio).unwrap());
            }
            Ok(min)
        })();
        let mut limits = vec![];
        if let Ok(x) = extent {
            for (r, a) in self.rows.iter().zip(&mut rows) {
                if r.role == Role::Reactant {
                    let y = a.mmol.unwrap() / positive(&r.ratio).unwrap();
                    if (x - y).abs() <= 1e-9 * y.max(x) {
                        limits.push(r.id);
                    }
                } else if r.role.product() {
                    *a = r.quantities(positive(&r.ratio).map(|c| c * x), self.reconcile);
                    if x == 0. {
                        a.checks.push(if self.reconcile {
                            "Zero theoretical amount. Yield undefined."
                        } else {
                            "Zero planned mass. Percentage undefined."
                        });
                    }
                }
            }
        }
        Results {
            rows,
            limits,
            issue: extent.err(),
        }
    }
}

use storage::Book;
#[derive(Default, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Sheet {
    #[serde(deserialize_with = "storage::read")]
    book: Book,
    #[serde(skip)]
    undo: Vec<Book>,
    #[serde(skip)]
    repeat: bool,
    #[serde(skip)]
    target: Option<u32>,
}
impl Sheet {
    pub fn export_csv(&self)->String { self.book.csv() }
    pub fn valid(&self) -> bool {
        self.book.valid()
    }
    fn remember(&mut self, b: Book) {
        if self.undo.len() >= 24 {
            self.undo.remove(0);
        }
        self.undo.push(b);
    }
    fn undo(&mut self) {
        if let Some(b) = self.undo.pop() {
            self.book = b;
            self.target = None;
        }
    }
    fn open(&mut self, data: &str) -> Result<(), &'static str> {
        let b: Book =
            serde_json::from_str(data).map_err(|_| "Choose an Oxiranyl worksheet JSON file.")?;
        if !b.valid() {
            return Err("Invalid worksheet. Current steps kept.");
        }
        self.remember(self.book.clone());
        self.book = b;
        self.target = None;
        Ok(())
    }
}

impl Candidate {
    // Never assign text by proximity. The user chooses both row and action.
    fn assignment(
        &self,
        r: &Row,
        reference: Option<u32>,
    ) -> Option<(&'static str, String, String)> {
        let n = value(&self.value)?;
        let old = match self.unit.as_str() {
            "eq" if !r.role.product() && Some(r.id) != reference => {
                ("planned eq", r.eq.clone(), self.value.clone())
            }
            "M" if r.form == Form::Stock && !r.role.product() => {
                ("active M", r.stock.clone(), self.value.clone())
            }
            "g/mL" if r.form == Form::Liquid && !r.role.product() => {
                ("density", r.density.clone(), self.value.clone())
            }
            "%" if r.form != Form::Stock && n <= 100. => {
                ("assay %", r.purity.clone(), self.value.clone())
            }
            "mg" | "g" if r.role.product() => (
                "isolated mg",
                r.isolated.clone(),
                if self.unit == "g" {
                    (n * 1000.).to_string()
                } else {
                    self.value.clone()
                },
            ),
            u if !r.role.product()
                && r.link.is_none()
                && Unit::ALL.iter().any(|v| v.name() == u) =>
            {
                (
                    "measured",
                    format!("{} {}", r.measured, r.unit.name()),
                    format!("{} {u}", self.value),
                )
            }
            _ => return None,
        };
        Some(old)
    }
    fn apply(&self, r: &mut Row, reference: Option<u32>) -> bool {
        let Some((field, _, v)) = self.assignment(r, reference) else {
            return false;
        };
        match field {
            "planned eq" => r.eq = v,
            "active M" => r.stock = v,
            "density" => r.density = v,
            "assay %" => r.purity = v,
            "isolated mg" => r.isolated = v,
            "measured" => {
                r.measured = self.value.clone();
                r.unit = Unit::ALL
                    .into_iter()
                    .find(|u| u.name() == self.unit)
                    .unwrap();
            }
            _ => return false,
        }
        true
    }
}

// Only called by explicit app tests using shipped synthetic fixtures.
impl Sheet {
    pub(crate) fn start_typing_check(&mut self) {
        let step = &mut self.book.steps[0];
        step.reviewed = true;
        step.reconcile = true;
        step.rows[1].unit = Unit::Umol;
    }

    pub(crate) fn check_practice_yield(&self, with_assay: bool) {
        let step = &self.book.steps[0];
        assert_eq!(step.rows[0].measured, "1.5");
        assert_eq!(step.rows[1].measured, "1200");
        assert_eq!(step.rows[2].isolated, "85");
        let result = step.calculate(&[]);
        assert_eq!(result.limits, vec![2]);
        let product = &result.rows[2];
        assert!((product.mg.unwrap() - 105.7272).abs() < 1e-10);
        if with_assay {
            assert_eq!(step.rows[2].purity, "100");
            assert!((product.yield_pct.unwrap() - 80.3955841070226).abs() < 1e-10);
        } else {
            assert!(product.yield_pct.is_none());
        }
    }

    pub(crate) fn exercise_import(&mut self, data: &J) {
        self.book.append(data, &[0], false).unwrap();
        let step = &mut self.book.steps[0];
        assert_eq!(step.rows.len(), 4);
        assert!(step
            .rows
            .iter()
            .all(|r| r.purity.is_empty() && r.eq.is_empty() && r.form == Form::Unknown));
        step.choose_reference(1);
        step.scale = "1.5".into();
        step.fill();
        step.desired = Some(3);
        step.rows[3].role = Role::Byproduct;
        // Synthetic UI exercise only. Do not supply any material assumptions.
        step.rows[1].eq = "0.8".into();
        step.reviewed = true;
        let result = step.calculate(&[]);
        assert_eq!(result.limits, vec![2]);
        assert!((result.rows[2].mmol.unwrap() - 1.2).abs() < 1e-9);
        let csv = self.book.csv();
        let json = serde_json::to_string(self).unwrap();
        let copy: Self = serde_json::from_str(&json).unwrap();
        assert_eq!(copy.book.csv(), csv);
        assert!(csv.contains("C4H8O2") && csv.contains(data["sha256"].as_str().unwrap()));
        use std::io::Write;
        for (name, body) in [("worksheet.json", json), ("worksheet.csv", csv)] {
            std::fs::File::create_new(name)
                .unwrap()
                .write_all(body.as_bytes())
                .unwrap();
        }
    }
    pub(crate) fn exercise_measured(&mut self) {
        let s = &mut self.book.steps[0];
        s.reconcile = true;
        s.rows[0].measured = "1.5".into();
        s.rows[1].measured = "1200".into();
        s.rows[1].unit = Unit::Umol;
        s.rows[2].isolated = "0".into();
        assert_eq!(s.calculate(&[]).rows[2].yield_pct, Some(0.));
    }
}
