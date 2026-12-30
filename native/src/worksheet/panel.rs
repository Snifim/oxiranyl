use super::*;
use crate::{
    appearance::{dropdown, entry},
    jobs::{pick, save, Jobs},
    small,
};
use base64::{engine::general_purpose::STANDARD, Engine};
use eframe::egui::{self, Ui};

fn input(ui: &mut Ui, id: egui::Id, buf: &mut String, hint: &str, max: usize) {
    entry(
        ui,
        ui.available_width(),
        egui::TextEdit::singleline(buf)
            .id(id)
            .char_limit(max)
            .horizontal_align(egui::Align::Center),
        hint,
        false,
    );
}
fn chooser<T: Copy + PartialEq>(
    ui: &mut Ui,
    id: &'static str,
    selected: &mut T,
    options: &[T],
    label: impl Fn(T) -> String,
) {
    dropdown(ui, id, ui.available_width(), label(*selected), |ui| {
        for &v in options {
            ui.selectable_value(selected, v, label(v));
        }
    });
}
fn fields(
    ui: &mut Ui,
    row: egui::Id,
    labels: &[&str],
    mut draw: impl FnMut(&mut Ui, usize, egui::Id),
) {
    let capacity = (ui.available_width() / 145.).floor().clamp(2., 6.) as usize;
    let count = labels.len().div_ceil(labels.len().div_ceil(capacity));
    for start in (0..labels.len()).step_by(count) {
        ui.push_id(start, |ui| {
            ui.columns(count.min(labels.len() - start), |cols| {
                for (i, cell) in cols.iter_mut().enumerate() {
                    let k = start + i;
                    if let Some(label) = labels.get(k) {
                        cell.vertical_centered(|ui| {
                            ui.add_sized(
                                [ui.available_width(), 18.],
                                egui::Label::new(egui::RichText::new(*label).size(13.)).truncate(),
                            )
                            .on_hover_text(match *label {
                                "Assay %" => "Percentage of the isolated mass that is the product. Leave blank if unknown.",
                                "Isolated mg" => "Total mass of the isolated sample before correcting for assay.",
                                _ => *label,
                            });
                            draw(ui, k, row.with(*label));
                        });
                    }
                }
            });
        });
    }
}
fn card(ui: &mut Ui, show: impl FnOnce(&mut Ui)) {
    egui::Frame::new()
        .fill(ui.visuals().faint_bg_color)
        .inner_margin(12)
        .corner_radius(14)
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            show(ui);
        });
}
fn yield_number(v: f64) -> String {
    // Avoid rounding a small positive yield to zero or hiding an overrun.
    if v > 0. && v < 0.01 {
        "<0.01".into()
    } else if v > 100. + 1e-10 && v < 100.01 {
        ">100".into()
    } else {
        format!("{v:.2}")
    }
}

fn product_label(r: &Row, a: &Amounts, reconcile: bool) -> String {
    if reconcile {
        return yield_label(r, a);
    }
    a.yield_pct.map_or_else(
        || "Use Reconcile for measured yield".into(),
        |v| format!("{}% of planned theoretical mass", yield_number(v)),
    )
}

fn yield_label(r: &Row, a: &Amounts) -> String {
    if let Some(v) = a.yield_pct {
        return format!("{}% yield", yield_number(v));
    }
    if !a.mg.is_some_and(|mg| mg > 0.) {
        return "Yield unavailable".into();
    }
    match (r.isolated.trim().is_empty(), r.purity.trim().is_empty()) {
        (true, true) => "Enter Isolated mg and Assay % for yield",
        (true, false) => "Enter Isolated mg for yield",
        _ if value(&r.isolated).is_none() => "Check Isolated mg for yield",
        (false, true) => "Enter Assay % for yield",
        _ => "Check Assay % for yield",
    }
    .into()
}
fn label(j: &J) -> &str {
    j.as_str().unwrap_or("—")
}
const REACTIONS: &[&str] = &["cdxml", "rxn", "mol", "sdf", "smi", "rsmi"];

impl Sheet {
    pub(crate) fn row_id(step: usize, participant: u32) -> egui::Id {
        egui::Id::new(("worksheet", step, participant))
    }

    pub(crate) fn choose_file() {
        pick(&["json"], storage::MAX_BYTES, |app, choice| {
            app.sheet.import_file(choice, &mut app.jobs);
        });
    }

    pub(crate) fn practice(&mut self, j: &mut Jobs) {
        self.import_file(
            Ok((
                "practice.json".into(),
                include_str!("../../../examples/worksheet/practice.json").into(),
            )),
            j,
        );
    }

    pub(crate) fn drop_files(&mut self, files: &[egui::DroppedFile], j: &mut Jobs) {
        let [file] = files else {
            j.status = "Drop a single worksheet or reaction file.".into();
            return;
        };
        let Some(path) = file.path.as_deref() else {
            j.status = "Choose a local worksheet or reaction file.".into();
            return;
        };
        let ext = path
            .extension()
            .and_then(|s| s.to_str())
            .unwrap_or("")
            .to_ascii_lowercase();
        let limit = if ext == "json" {
            storage::MAX_BYTES
        } else if REACTIONS.contains(&ext.as_str()) {
            2097152
        } else {
            j.status = "Drop worksheet JSON, CDXML, RXN, MOL, SDF, SMI or RSMI.".into();
            return;
        };
        self.import_file(crate::jobs::read_text_file(path, limit), j);
    }

    fn import_file(&mut self, choice: Result<(String, String), String>, j: &mut Jobs) {
        match choice {
            Err(e) => j.status = e,
            Ok((n, s)) if n.to_ascii_lowercase().ends_with(".json") => match self.open(&s) {
                Ok(()) => {
                    j.status = format!("Opened {n}. Undo restores the previous sheet.");
                    j.scheme = J::Null;
                    self.repeat = false;
                }
                Err(e) => j.status = e.into(),
            },
            Ok((n, s)) => {
                j.scheme = J::Null;
                j.reaction.clear();
                self.repeat = false;
                j.file("scheme", &n, &s);
            }
        }
    }

    fn importer(&mut self, ui: &mut Ui, j: &mut Jobs) {
        ui.add_enabled_ui(!j.busy(), |ui| {
            ui.horizontal_wrapped(|ui| {
                if ui
                    .button("Open reaction…")
                    .on_hover_text("CDXML, RXN V2000, MOL, SDF or Reaction SMILES")
                    .clicked()
                {
                    pick(REACTIONS, 2097152, |app, choice| {
                        app.sheet.import_file(choice, &mut app.jobs);
                    });
                }
                let w = (ui.max_rect().width() - 295.).clamp(150., 480.);
                if entry(
                    ui,
                    w,
                    egui::TextEdit::singleline(&mut j.reaction).id_salt("reaction"),
                    "Reaction SMILES",
                    false,
                )
                .changed()
                {
                    j.scheme = J::Null;
                    self.repeat = false;
                }
                if ui
                    .add_enabled(
                        !j.reaction.trim().is_empty(),
                        egui::Button::new("Read reaction"),
                    )
                    .clicked()
                {
                    j.scheme = J::Null;
                    self.repeat = false;
                    j.file("scheme", "reaction.smi", &j.reaction.clone());
                }
            });
        });
        let steps = list(&j.scheme["steps"]);
        if steps.is_empty() {
            small(
                ui,
                "Drop a worksheet JSON or reaction file here. Only public or synthetic inputs.",
            );
            return;
        }
        ui.horizontal_wrapped(|ui| {
            ui.strong("Import preview");
            for i in 0..steps.len() {
                if ui
                    .selectable_value(&mut j.step, i, format!("Group {}", i + 1))
                    .changed()
                {
                    self.repeat = false;
                }
            }
        });
        for w in list(&j.scheme["warnings"]) {
            small(ui, label(w));
        }
        let Some(step) = steps.get(j.step) else {
            return;
        };
        for r in list(&step["rows"]) {
            ui.label(format!(
                "{}   ·   {}   ·   {} g/mol   ·   ratio {}",
                label(&r["role"]),
                label(&r["formula"]),
                display(r["mw"].as_f64()),
                display(r["equiv"].as_f64())
            ));
        }
        if step["balanced"] != true {
            ui.label("No unique positive balance. Review the complete equation.");
        }
        let dup = (0..steps.len()).any(|i| self.book.duplicate(&j.scheme, i));
        if dup {
            ui.checkbox(
                &mut self.repeat,
                "Match found. Allow a separate copy of the same reaction",
            );
        }
        let mut indices = vec![];
        let count = steps.len();
        ui.horizontal_wrapped(|ui| {
            if ui.button("Append reviewed step").clicked() {
                indices.push(j.step);
            }
            if count > 1 && ui.button("Append all as separate steps").clicked() {
                indices.extend(0..count);
            }
            if ui.button("Cancel import").clicked() {
                j.scheme = J::Null;
                self.repeat = false;
            }
        });
        if !indices.is_empty() {
            let old = self.book.clone();
            match self.book.append(&j.scheme, &indices, self.repeat) {
                Ok(()) => {
                    self.remember(old);
                    self.target = None;
                    self.repeat = false;
                    j.status = "Imported. Review each step independently.".into();
                    j.scheme = J::Null;
                }
                Err(e) => j.status = e.into(),
            }
        }
    }
    pub fn show(&mut self, ui: &mut Ui, j: &mut Jobs) {
        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new("Stoichiometry").strong().size(21.));
            if ui
                .add_enabled(!j.busy(), egui::Button::new("Open worksheet…"))
                .clicked()
            {
                Self::choose_file();
            }
            if ui
                .add_enabled(!j.busy(), egui::Button::new("Try practice worksheet"))
                .clicked()
            {
                self.practice(j);
            }
            if ui.button("Save worksheet…").clicked() {
                j.status = if self.valid() {
                    save("worksheet.json", &serde_json::to_vec(&self.book).unwrap())
                } else {
                    "Check worksheet size and fields before saving.".into()
                };
            }
            if ui
                .add_enabled(!self.undo.is_empty(), egui::Button::new("Undo"))
                .clicked()
            {
                self.undo();
            }
        });
        self.importer(ui, j);
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            for i in 0..self.book.steps.len() {
                if ui
                    .selectable_value(&mut self.book.active, i, format!("Step {}", i + 1))
                    .changed()
                {
                    self.target = None;
                }
            }
            if ui
                .add_enabled(self.book.steps.len() < 64, egui::Button::new("New step"))
                .clicked()
            {
                self.remember(self.book.clone());
                self.target = None;
                self.book.active = self.book.steps.len();
                self.book.steps.push(Step::empty());
            }
        });
        let idx = self.book.active;
        let stale = self.book.stale(idx);
        let mut step = self.book.steps[idx].clone();
        let can_add = self.book.steps.iter().map(|s| s.rows.len()).sum::<usize>() < 1000;
        ui.push_id(("step",idx),|ui|{
            step.controls(ui,can_add,&mut self.target);
            let result=step.calculate(&stale);
            if let Some(issue)=result.issue {ui.label(issue);}
            else{
                let names=result.limits.iter().filter_map(|id|step.row(Some(*id)).map(Row::title)).collect::<Vec<_>>();
                ui.strong(format!("{}   ·   {}",if names.len()>1{"Co-limiting"}else{"Limiting"},names.join("  +  ")));
                if let Some((r,a))=step.rows.iter().zip(&result.rows).find(|(r,_)|Some(r.id)==step.desired){
                    ui.label(format!("{}   ·   {} mmol   ·   {} mg theoretical   ·   {}",r.title(),display(a.mmol),display(a.mg),product_label(r, a, step.reconcile)));
                    if a.yield_pct.is_some_and(|p|p>100.+1e-10){ui.colored_label(crate::appearance::error(ui.visuals().dark_mode),if step.reconcile {"Check yield above 100%"} else {"Isolated amount exceeds planned theoretical mass"});}
                }
            }
            if step.rows.len()>1 {
                ui.collapsing("Review all amounts",|ui|{
                    let rows=step.rows.iter().zip(&result.rows).map(|(r,a)|vec![
                        r.title(),format!("{:?}",r.role),display(a.mmol),display(a.mg),display(a.ml),a.yield_pct.map_or_else(||"—".into(),yield_number)
                    ]).collect::<Vec<_>>();
                    crate::table::show(ui,"quantities",&["Participant","Role","mmol","mg","mL",if step.reconcile {"Yield %"} else {"% of plan"}],&rows,None);
                    small(ui, "Product mg is theoretical. A dash means unavailable or unused.");
                    small(ui, if step.reconcile {
                        "Yield uses assay-adjusted isolated mass and the limiting measured reactant."
                    } else {
                        "% of plan compares assay-adjusted isolated mass with planned theoretical mass. Switch to Reconcile for measured yield."
                    });
                });
            }
            let mut remove=None;
            let mut up=None;
            for (k,(r,a)) in step.rows.iter_mut().zip(&result.rows).enumerate(){
                ui.push_id(("row",r.id),|ui|card(ui,|ui|{
                    ui.horizontal_wrapped(|ui|{
                        ui.strong(format!("#{}",r.id));
                        if !step.reconcile && step.reference==Some(r.id){ui.label("Reference");}
                        if step.desired==Some(r.id){ui.label("Desired product");}
                        if result.limits.contains(&r.id){ui.label("Limiting");}
                        if let Some(o)=&r.origin{
                            ui.label(&o.formula);
                            if o.review {ui.label("Check identity and stereo");}
                        }
                        if k>0 && ui.button("Move up").clicked(){up=Some(k);}
                        if ui.button("Remove").clicked(){remove=Some(k);}
                    });
                    r.fields(ui,idx,step.reconcile,step.reference==Some(r.id));
                    if step.reconcile && r.role==Role::Reactant {
                        for from in 0..idx {
                            if self.book.stale(from).is_empty(){
                                if let Some((link,n))=self.book.available(from,idx,r){
                                    if r.link.as_ref()!=Some(&link) || value(&r.measured)!=Some(n){
                                        if ui.button(format!("Confirm all {} mmol from step {} · #{}",display(Some(n)),from+1,link.product)).clicked(){
                                            r.link=Some(link); r.measured=n.to_string(); r.unit=Unit::Mmol;
                                        }
                                    }
                                }
                            }
                        }
                        if let Some(link)=r.link.clone() {
                            ui.horizontal_wrapped(|ui|{
                                ui.label(format!("From step {} · #{} · revision {}",link.step+1,link.product,link.revision));
                                if ui.button("Unlink and clear").clicked(){r.link=None;r.measured.clear();}
                            });
                        }
                    }
                    r.details(ui,a,&mut j.status,step.reconcile);
                }));
            }
            if let Some(k)=remove {step.rows.remove(k);}
            if let Some(k)=up{step.rows.swap(k,k-1);}
            if !step.row(step.reference).is_some_and(|r|r.role==Role::Reactant){step.reference=None;}
            if !step.row(step.desired).is_some_and(|r|r.role==Role::Product){step.desired=None;}
            if !step.history.is_empty(){
                ui.collapsing(format!("Change history   ·   {}",step.history.len()),|ui|{
                    for line in step.history.iter().rev(){small(ui,line);}
                });
            }
        });
        if step != self.book.steps[idx] {
            step.record(&self.book.steps[idx]);
            let old = self.book.clone();
            self.book.steps[idx] = step;
            if self.valid() {
                self.remember(old);
            } else {
                self.book = old;
                j.status = "Edit exceeds worksheet limits. Previous values retained.".into();
            }
            ui.ctx().request_repaint();
        }
    }
}

impl Step {
    fn controls(&mut self, ui: &mut Ui, can_add: bool, target: &mut Option<u32>) {
        if let Some(src) = &self.source {
            let heading = format!(
                "Source and annotations   ·   Group {}   ·   {}",
                src.step,
                if src.balanced {
                    "Balanced on import"
                } else {
                    "Check balance"
                }
            );
            ui.collapsing(heading,|ui|{
                small(ui,&format!("RDKit {}   ·   Step ID {}",src.rdkit,if src.source_id.is_empty(){"—"}else{&src.source_id}));
                ui.label(format!("SHA-256   {}",src.sha256));
                for warning in &src.warnings {small(ui,warning);}
                if !src.notes.is_empty(){
                    ui.label("Choose a participant to assign a suggestion. Verify the meaning of any percentage. Measured inputs appear in Reconcile.");
                    let selected=self.rows.iter().find(|r|Some(r.id)==*target).map(Row::title).unwrap_or("Choose participant".into());
                    dropdown(ui,"target",260.,selected,|ui|{
                        for r in &self.rows {ui.selectable_value(target,Some(r.id),r.title());}
                    });
                    for note in &src.notes{
                        ui.label(format!("{} arrow · object {} · {}",note.side,note.r#ref,note.text));
                        for c in &note.candidates{
                            if let Some(r)=self.rows.iter_mut().find(|r|Some(r.id)==*target){
                                if let Some((field,old,new))=c.assignment(r,self.reference){
                                    ui.horizontal_wrapped(|ui|{
                                        ui.label(format!("{} · {field} · {} → {new}",r.title(),if old.is_empty(){"blank"}else{&old}));
                                        if ui.button("Confirm assignment").clicked() && c.apply(r,self.reference){
                                            self.history.push(format!("Object {} · {} · #{} {field} = {new}",note.r#ref,note.text,r.id));
                                        }
                                    });
                                }else{small(ui,&format!("{} {} · Check selected role and form",c.value,c.unit));}
                            }
                        }
                    }
                }
            });
        }
        ui.horizontal_wrapped(|ui| {
            use crate::appearance::{views,Pane};
            if let Some(next) = views(ui,"amount_mode","Worksheet",usize::from(self.reconcile),&[
                Pane::new(0,"Plan","Calculate amounts from equivalents"),
                Pane::new(1,"Reconcile","Calculate from measured amounts and isolated product"),
            ]) { self.reconcile = next == 1; }
            if !self.reconcile {
                ui.label("Reference mmol");
                entry(
                    ui,
                    115.,
                    egui::TextEdit::singleline(&mut self.scale)
                        .id_salt("reference-mmol")
                        .char_limit(64),
                    "Scale",
                    false,
                );
                let reference_valid = self
                    .row(self.reference)
                    .and_then(|r| positive(&r.ratio))
                    .is_some();
                let ready = reference_valid && self.rows.iter().any(|r| {
                        r.role == Role::Reactant && r.eq.is_empty() && positive(&r.ratio).is_some()
                    });
                if ui
                    .add_enabled(ready, egui::Button::new("Fill blank equivalents"))
                    .on_hover_text("Use equation coefficients for empty reactant fields. Keep entered equivalents.")
                    .on_disabled_hover_text("Choose a reference with a coefficient and a reactant with a coefficient and blank equivalents.")
                    .clicked()
                {
                    self.fill();
                }
                if !ready && self.rows.len()>1 {
                    if !reference_valid { small(ui, "Choose a reference with a coefficient."); }
                    else if self.rows.iter().any(|r|r.role==Role::Reactant && r.eq.is_empty()) {
                        small(ui, "Enter coefficients for blank reactant equivalents.");
                    }
                }
            }
            if ui
                .add_enabled(can_add, egui::Button::new("Add row"))
                .clicked()
            {
                self.add();
            }
        });
        if self.reconcile {
            small(ui,"Active stock molarity already accounts for assay.");
        } else {
            small(ui,"Reference = 1 eq. Enter equivalents before changing it.");
        }
        ui.horizontal_wrapped(|ui| {
            for (role, selection, placeholder, id) in [
                (
                    Role::Reactant,
                    self.reference,
                    "Choose reference",
                    "reference",
                ),
                (
                    Role::Product,
                    self.desired,
                    "Choose desired product",
                    "desired",
                ),
            ] {
                if self.reconcile && role == Role::Reactant {
                    continue;
                }
                let mut next = selection;
                let current = self
                    .row(selection)
                    .map(|r| {
                        format!(
                            "{} · {}",
                            if role == Role::Product {
                                "Product"
                            } else {
                                "Reference"
                            },
                            r.title()
                        )
                    })
                    .unwrap_or(placeholder.into());
                dropdown(ui, id, 240., current, |ui| {
                    for r in self.rows.iter().filter(|r| r.role == role) {
                        let enabled = role != Role::Reactant
                            || self.reference.is_none()
                            || positive(&r.eq).is_some();
                        ui.add_enabled_ui(enabled, |ui| {
                            ui.selectable_value(&mut next, Some(r.id), r.title());
                        });
                    }
                });
                if let Some(id) = next {
                    if role == Role::Reactant {
                        self.choose_reference(id);
                    } else {
                        self.desired = next;
                    }
                }
            }
        });
        ui.add_enabled(
            self.complete().is_ok(),
            egui::Checkbox::new(
                &mut self.reviewed,
                "I verified the equation, roles and material identities",
            ),
        );
    }
}
impl Row {
    fn fields(&mut self, ui: &mut Ui, step: usize, measured: bool, reference: bool) {
        let prod = self.role.product();
        let extra = if prod {
            "Isolated mg"
        } else {
            match self.form {
                Form::Liquid => "Density g/mL",
                Form::Stock => "Active mol/L",
                _ => "Purity %",
            }
        };
        let mut labels = vec![
            "Substance",
            "Role",
            if prod { "Assay %" } else { "Form" },
            "g/mol",
            "Coefficient",
            extra,
        ];
        if !prod {
            if measured {
                labels.extend(["Measured", "Unit"]);
            } else {
                labels.push("Planned eq");
            }
        }
        if !prod && self.form == Form::Liquid {
            labels.push("Purity %");
        }
        labels.push("Material basis");
        // This UI is scoped by step and participant. Result labels can appear
        // mid-keystroke and columns can wrap, so never use layout order for focus.
        let row = Sheet::row_id(step, self.id);
        fields(ui, row, &labels, |ui, k, id| match labels[k] {
            "Substance" => input(ui, id, &mut self.name, "Name", 256),
            "Role" => {
                let old = self.role;
                chooser(
                    ui,
                    "role",
                    &mut self.role,
                    &[
                        Role::Unassigned,
                        Role::Reactant,
                        Role::Agent,
                        Role::Catalyst,
                        Role::Solvent,
                        Role::Product,
                        Role::Byproduct,
                    ],
                    |v| format!("{v:?}"),
                );
                if self.role != old {
                    if self.link.take().is_some() {
                        self.measured.clear();
                    }
                    if self.role.required() != old.required() {
                        self.ratio.clear();
                    }
                    if self.role.product() != old.product() {
                        self.purity.clear();
                        self.form = Form::Unknown;
                    }
                }
            }
            "Form" => chooser(
                ui,
                "form",
                &mut self.form,
                &[Form::Unknown, Form::Solid, Form::Liquid, Form::Stock],
                |v| format!("{v:?}"),
            ),
            "g/mol" => input(ui, id, &mut self.mw, "Mass", 64),
            "Coefficient" if self.role.required() => input(ui, id, &mut self.ratio, "Ratio", 64),
            "Planned eq" if reference => {
                ui.add_sized([ui.available_width(), 30.], egui::Label::new("1"));
            }
            "Planned eq" => input(ui, id, &mut self.eq, "Equivalents", 64),
            "Purity %" | "Assay %" => input(ui, id, &mut self.purity, "Unknown", 64),
            "Density g/mL" => input(ui, id, &mut self.density, "Density", 64),
            "Active mol/L" => input(ui, id, &mut self.stock, "Molarity", 64),
            "Isolated mg" => input(ui, id, &mut self.isolated, "Mass", 64),
            "Measured" => {
                ui.add_enabled_ui(self.link.is_none(), |ui| {
                    input(ui, id, &mut self.measured, "Amount", 64)
                });
            }
            "Unit" => {
                ui.add_enabled_ui(self.link.is_none(), |ui| {
                    chooser(ui, "unit", &mut self.unit, &Unit::ALL, |u| u.name().into())
                });
            }
            "Material basis" => input(ui, id, &mut self.basis, "Salt / solvate", 256),
            _ => {
                ui.label("—");
            }
        });
    }
    fn details(&self, ui: &mut Ui, a: &Amounts, status: &mut String, reconcile: bool) {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("{} mmol", display(a.mmol)));
            if self.role.product() {
                ui.label(format!(
                    "{} mg theoretical   ·   {}",
                    display(a.mg),
                    product_label(self, a, reconcile)
                ));
            } else {
                if a.mg.is_some() {
                    ui.label(format!("{} mg", display(a.mg)));
                }
                if a.ml.is_some() {
                    ui.label(format!("{} mL", display(a.ml)));
                }
            }
        });
        if !a.checks.is_empty() {
            let msg = a.checks.join("   ·   ");
            if a.yield_pct.is_some_and(|p| p > 100. + 1e-10) {
                ui.colored_label(crate::appearance::error(ui.visuals().dark_mode), msg);
            } else {
                small(ui, &msg);
            }
        }
        if let Some(o) = &self.origin {
            ui.collapsing(
                format!(
                    "Original {}   ·   {}   ·   balanced ratio {}",
                    o.role,
                    o.formula,
                    display(o.ratio)
                ),
                |ui| {
                    ui.label(format!(
                        "Record {}   ·   {}   ·   {} g/mol",
                        o.record,
                        o.name,
                        mass_text(o.mw)
                    ));
                    ui.label(&o.smiles);
                    if !o.svg.is_empty() && ui.button("Save SVG").clicked() {
                        *status = match STANDARD.decode(o.svg.as_bytes()) {
                            Ok(data) => save("structure.svg", &data),
                            Err(_) => "Drawing unavailable".into(),
                        };
                    }
                },
            );
        }
    }
}

#[test]
fn yield_readout_preserves_unknown_zero_and_overrun() {
    let mut sample = Row {
        role: Role::Product,
        mw: "88.106".into(),
        ..Default::default()
    };
    for (mg, assay, expected) in [
        ("", "", "Enter Isolated mg and Assay % for yield"),
        ("85", "", "Enter Assay % for yield"),
        ("85", "0", "Check Assay % for yield"),
        ("85", "101", "Check Assay % for yield"),
        ("85", "95", "76.38% yield"),
        ("85", "100", "80.40% yield"),
        ("0", "", "0.00% yield"),
        ("", "100", "Enter Isolated mg for yield"),
        ("0.001", "100", "<0.01% yield"),
        ("105.728", "100", ">100% yield"),
    ] {
        sample.isolated = mg.into();
        sample.purity = assay.into();
        let a = sample.quantities(Some(1.2), true);
        assert_eq!(product_label(&sample, &a, true), expected);
        let plan = product_label(&sample, &a, false);
        if a.yield_pct.is_some() {
            assert!(plan.ends_with("% of planned theoretical mass"));
        } else {
            assert_eq!(plan, "Use Reconcile for measured yield");
        }
    }
    assert_eq!(
        yield_label(&sample, &sample.quantities(Some(0.), true)),
        "Yield unavailable"
    );
}
