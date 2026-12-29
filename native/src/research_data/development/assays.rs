//! The practice pair has no link to a project, a model, or individual public measurements.
use super::*;
use serde::Serialize;
use serde_json::json;

mod public;
#[cfg(test)]
mod tests;
mod view;
mod worksheet;
pub(crate) use worksheet::read_assay;

const SCOPE: &str = "Invented measurements only. Even matching results cannot establish independent replication, BBB penetration or unbound brain exposure.";
const ER: &str =
    "Raw efflux ratio = B→A / A→B. Below 2.5 is lower. Exactly 2.5 and above are upper.";
const PAMPA: &str = "Brain-lipid PAMPA in 10⁻⁶ cm/s. Below 10 is lower and above 10 is upper. Exactly 10 has no class.";
const PROTOCOL: [&str; 4] = [
    "Matched conditions",
    "Different agitation",
    "Other protocol difference",
    "Unknown controls",
];
const FORM: [&str; 3] = ["Same tested form", "Different forms", "Form unknown"];
const ORIGIN: [&str; 3] = ["Distinct experiments", "Same experiment", "Origin unknown"];
const ASSUMPTIONS: &str = "Matched conditions assume the same assay arm, cell or membrane preparation, pH, timing, agitation, recovery checks and controls. Origins and tested forms are stipulated for practice.";
const EXAMPLES: [&str; 7] = [
    "Efflux near 2.5",
    "Different agitation",
    "Bound at 2.5",
    "Brain lipid at 10",
    "BCRP species",
    "Concentration change",
    "Reused observation",
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Method {
    Pgp,
    Bcrp,
    Mouse,
    Knockout,
    UnknownCells,
    Normalized,
    Log,
    Brain,
    Gut,
}
use Method::*;
const METHODS_LIST: [(Method, &str); 9] = [
    (Pgp, "Human P-gp · raw ER"),
    (Bcrp, "Human BCRP · raw ER"),
    (Mouse, "Mouse Bcrp · raw ER"),
    (Knockout, "BCRP · MDR1 knockout"),
    (UnknownCells, "BCRP · unknown cells"),
    (Normalized, "Parental-normalized ER"),
    (Log, "Log ER"),
    (Brain, "Brain-lipid PAMPA"),
    (Gut, "GI PAMPA"),
];

impl Method {
    fn name(self) -> &'static str {
        METHODS_LIST.iter().find(|x| x.0 == self).unwrap().1
    }
    fn unit(self) -> &'static str {
        match self {
            Brain | Gut => "10⁻⁶ cm/s",
            Log => "log ratio",
            Normalized => "normalized ratio",
            _ => "ratio",
        }
    }
    fn rule(self) -> Option<&'static str> {
        match self {
            Pgp | Bcrp => Some(ER),
            Brain => Some(PAMPA),
            _ => None,
        }
    }
    fn restriction(self) -> Option<&'static str> {
        match self {
            Mouse=>Some("Mouse transporter. Verify species and use the human arm."),
            Knockout=>Some("Edited cell background. Match the original cell line and inhibitor arm."),
            UnknownCells=>Some("Unknown cell background. Verify the cell line and parental controls."),
            Normalized=>Some("Parental normalization changes the ratio. Retrieve the original directional quotient."),
            Log=>Some("Log scale excluded. Retrieve the original untransformed ratio."),
            Gut=>Some("GI membrane excluded. Use a brain-lipid permeability measurement."),
            _=>None
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Relation {
    Exact,
    Less,
    AtMost,
    AtLeast,
    Greater,
}
use Relation::*;
const RELATIONS: [(Relation, &str); 5] = [
    (Exact, "="),
    (Less, "<"),
    (AtMost, "≤"),
    (AtLeast, "≥"),
    (Greater, ">"),
];

// Millionths keep both the source convention at equality and subtraction exact.
const SCALE: i64 = 1_000_000;
fn number(text: &str) -> Option<i64> {
    let s = text.trim();
    let (a, b) = s.split_once('.').unwrap_or((s, ""));
    if a.is_empty()
        || a.len() > 9
        || b.len() > 6
        || s.ends_with('.')
        || !s.bytes().all(|x| x.is_ascii_digit() || x == b'.')
        || b.contains('.')
    {
        return None;
    }
    let n = a.parse::<i64>().ok()? * SCALE
        + if b.is_empty() {
            0
        } else {
            b.parse::<i64>().ok()? * 10i64.pow(6 - b.len() as u32)
        };
    (n > 0).then_some(n)
}
fn decimal(n: i64) -> String {
    let abs = n.abs();
    let s = format!(
        "{}{}.{:06}",
        if n < 0 { "-" } else { "" },
        abs / SCALE,
        abs % SCALE
    );
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
enum Side {
    Lower,
    Upper,
    Tie,
    Indeterminate,
}
impl Side {
    fn label(self) -> &'static str {
        match self {
            Self::Lower => "Lower",
            Self::Upper => "Upper",
            Self::Tie => "Unclassified tie",
            Self::Indeterminate => "Bound spans classes or includes an unclassified tie",
        }
    }
    fn known(self) -> bool {
        matches!(self, Self::Lower | Self::Upper)
    }
}
fn classify(method: Method, r: Relation, n: i64) -> Option<Side> {
    method.rule()?;
    let brain = method == Brain;
    let cutoff = if brain { 10 * SCALE } else { 5 * SCALE / 2 };
    let upper = n > cutoff || (!brain && n == cutoff);
    use Side::*;
    Some(match r {
        Exact if brain && n == cutoff => Tie,
        Exact if upper => Upper,
        Exact => Lower,
        Less if n <= cutoff => Lower,
        AtMost if n < cutoff => Lower,
        Greater if n >= cutoff => Upper,
        AtLeast if upper => Upper,
        _ => Indeterminate,
    })
}

#[derive(Clone, PartialEq)]
struct Row {
    method: Method,
    relation: Relation,
    value: String,
    concentration: String,
}
impl Row {
    fn new(method: Method, value: &str, concentration: &str) -> Self {
        Self {
            method,
            relation: Exact,
            value: value.into(),
            concentration: concentration.into(),
        }
    }
    fn change_method(&mut self, method: Method) {
        if self.method != method {
            self.method = method;
            self.value.clear();
            self.relation = Exact;
            self.concentration.clear();
        }
    }
    fn check(&self, name: &str, issues: &mut Vec<String>) -> Reading {
        if let Some(message) = self.method.restriction() {
            issues.push(format!("{name} · {message}"));
        }
        let mut parse = |text: &str, field: &str| {
            let v = number(text);
            if v.is_none() {
                let reason = if text.trim().is_empty() {
                    "missing"
                } else {
                    "invalid"
                };
                issues.push(format!("{name} · {field} {reason}. Enter a positive decimal with up to nine integer and six fractional digits."));
            }
            v
        };
        let concentration = parse(&self.concentration, "Final concentration (µM)");
        let value = self
            .method
            .rule()
            .and_then(|_| parse(&self.value, "Measurement"));
        Reading {
            method: self.method.name(),
            unit: self.method.unit(),
            relation: RELATIONS.iter().find(|x| self.relation == x.0).unwrap().1,
            concentration_um: concentration.map(decimal),
            value: value.map(decimal),
            cutoff: self.method.rule(),
            side: value.and_then(|v| classify(self.method, self.relation, v)),
        }
    }
}

#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Reading {
    method: &'static str,
    unit: &'static str,
    relation: &'static str,
    concentration_um: Option<String>,
    value: Option<String>,
    cutoff: Option<&'static str>,
    side: Option<Side>,
}
#[derive(Serialize)]
#[serde(rename_all = "camelCase")]
struct Assessment {
    a: Reading,
    b: Reading,
    protocol: &'static str,
    tested_form: &'static str,
    origin: &'static str,
    issues: Vec<String>,
    comparable: bool,
    difference_b_minus_a: Option<String>,
    same_side: Option<bool>,
    assumptions: &'static str,
    limitation: &'static str,
}
#[derive(PartialEq)]
struct Pair {
    rows: [Row; 2],
    protocol: usize,
    form: usize,
    origin: usize,
}
impl Pair {
    fn example(i: usize) -> Self {
        let mut p = Self {
            rows: [Row::new(Pgp, "2.4", "10"), Row::new(Pgp, "2.5", "10")],
            protocol: 0,
            form: 0,
            origin: 0,
        };
        match i {
            1 => p.protocol = 1,
            2 => p.rows[1].relation = AtMost,
            3 => p.rows = [Row::new(Brain, "9", "50"), Row::new(Brain, "10", "50")],
            4 => p.rows = [Row::new(Bcrp, "3", "5"), Row::new(Mouse, "4", "5")],
            5 => p.rows[1].concentration = "1".into(),
            6 => {
                p.rows[1] = p.rows[0].clone();
                p.origin = 1;
            }
            _ => (),
        }
        p
    }
    fn assess(&self) -> Assessment {
        let mut issues = Vec::new();
        let [left, right] = &self.rows;
        let a = left.check("A", &mut issues);
        let b = right.check("B", &mut issues);
        if left.method != right.method {
            issues.push(
                "Different methods or targets. Match the exact endpoint, species and assay arm."
                    .into(),
            );
        }
        if a.concentration_um.is_some()
            && b.concentration_um.is_some()
            && a.concentration_um != b.concentration_um
        {
            issues.push(
                "Different concentrations. Find matching final assay concentrations in µM.".into(),
            );
        }
        if self.form != 0 {
            issues.push("Verify identical tested material, salt and stereochemistry.".into());
        }
        if self.protocol != 0 {
            issues.push(
                "Check the original methods. Match conditions and controls before comparing."
                    .into(),
            );
        }
        if self.origin != 0 {
            issues.push("Trace sample IDs to two distinct experiments. Multiple citations can reuse one result.".into());
        }
        let comparable = issues.is_empty();
        let difference_b_minus_a =
            if comparable && left.relation == Exact && right.relation == Exact {
                number(&right.value)
                    .zip(number(&left.value))
                    .map(|(r, l)| decimal(r - l))
            } else {
                None
            };
        let same_side = a
            .side
            .zip(b.side)
            .filter(|(x, y)| comparable && x.known() && y.known())
            .map(|(x, y)| x == y);
        Assessment {
            a,
            b,
            issues,
            comparable,
            difference_b_minus_a,
            same_side,
            protocol: PROTOCOL[self.protocol],
            tested_form: FORM[self.form],
            origin: ORIGIN[self.origin],
            assumptions: ASSUMPTIONS,
            limitation: SCOPE,
        }
    }
}

#[derive(Default)]
pub(super) struct Comparison {
    pub(super) view: usize,
    worksheet: worksheet::Sheet,
    example: usize,
    pair: Pair,
    evidence: public::Selection,
}
impl Default for Pair {
    fn default() -> Self {
        Self::example(0)
    }
}
impl Comparison {
    pub(super) fn open(&mut self, worksheet: bool) {
        self.view = if worksheet { 2 } else { 0 };
    }
    pub(super) fn check_report(&mut self, data:Result<String,String>){
        self.worksheet.check_report(data);
    }
    pub(super) fn import(&mut self, data: Result<String, String>) {
        self.worksheet.import(data);
    }
    fn edited(&self) -> bool {
        self.pair != Pair::example(self.example)
    }
    pub(super) fn packet(&self) -> J {
        json!({"schema":"oxiranyl-assay-comparison/1","activeView":view::VIEWS[self.view],
            "inventedPair":{"preset":EXAMPLES[self.example],"edited":self.edited(),
                "assessment":self.pair.assess()},
            "worksheet":"Separate export only","publicEvidence":self.evidence.packet(),"independentValidation":false,"trainingAdmissions":0})
    }
}
