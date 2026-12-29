use super::*;
pub(super) const VIEWS: [&str; 3] = ["Practice pair", "Public evidence", "Worksheet"];

pub(super) fn select<T: Copy + PartialEq>(
    ui: &mut Ui,
    id: &'static str,
    width: f32,
    caption: &str,
    current: &mut T,
    items: &[(T, &str)],
) {
    let selected = items.iter().find(|(k, _)| k == current).unwrap().1;
    let label = ui.label(caption);
    // Move keyboard focus inside the popup on opening. Egui otherwise tabs
    // through controls behind the menu before reaching the first choice.
    let popup = ui.make_persistent_id((id, "open"));
    let was_open = ui.data(|d| d.get_temp::<bool>(popup).unwrap_or_default());
    let mut open = false;
    let mut chosen = false;
    let response = appearance::dropdown(ui, id, width, selected, |ui| {
        open = true;
        let mut options = Vec::with_capacity(items.len());
        for (k, name) in items {
            let option = ui.selectable_value(current, *k, *name);
            if option.clicked() {
                chosen = true;
                ui.memory_mut(|m| m.close_popup());
            }
            options.push(option);
        }
        if !was_open {
            if let Some(index) = items.iter().position(|(key, _)| key == current) {
                options[index].request_focus();
            }
        } else if let Some(i) = options.iter().position(|r| r.has_focus()) {
            // Keep arrow navigation inside this menu. Without a focus lock the
            // parent can also process the key and move focus past the target.
            ui.memory_mut(|m| {
                m.set_focus_lock_filter(
                    options[i].id,
                    egui::EventFilter {
                        vertical_arrows: true,
                        ..Default::default()
                    },
                )
            });
            let n = options.len();
            let target = ui.input_mut(|input| {
                if input.consume_key(egui::Modifiers::NONE, egui::Key::ArrowUp) {
                    Some((i + n - 1) % n)
                } else if input.consume_key(egui::Modifiers::NONE, egui::Key::ArrowDown) {
                    Some((i + 1) % n)
                } else {
                    None
                }
            });
            if let Some(j) = target {
                options[j].request_focus();
            }
        }
    })
    .labelled_by(label.id);
    ui.data_mut(|d| d.insert_temp(popup, open && !chosen));
    #[cfg(test)]
    ui.data_mut(|d| d.insert_temp(egui::Id::new(("assay_control", id)), response.id));
    if chosen {
        response.request_focus();
    }
}
fn input(ui: &mut Ui, label: &str, id: &'static str, value: &mut String) {
    ui.vertical_centered(|ui| {
        let title = ui.label(label);
        appearance::entry(
            ui,
            ui.available_width(),
            egui::TextEdit::singleline(value).id_salt(id),
            "Decimal",
            false,
        )
        .labelled_by(title.id);
    });
}

impl Row {
    fn show(&mut self, ui: &mut Ui, name: &'static str) {
        ui.push_id(name, |ui| {
            block(ui, |ui| {
                let mut method = self.method;
                select(
                    ui,
                    "method",
                    ui.available_width(),
                    name,
                    &mut method,
                    &METHODS_LIST,
                );
                self.change_method(method);
                if self.method.rule().is_some() {
                    ui.columns(2, |c| {
                        select(
                            &mut c[0],
                            "bound",
                            120.,
                            "Relation",
                            &mut self.relation,
                            &RELATIONS,
                        );
                        input(
                            &mut c[1],
                            self.method.unit(),
                            "measurement",
                            &mut self.value,
                        );
                    });
                } else {
                    small(ui, "Outside comparison scope. Measurement disabled.");
                }
                input(ui, "Final µM", "dose", &mut self.concentration);
            });
        });
    }
}

impl Assessment {
    fn show(&self, ui: &mut Ui, edited: bool) {
        block(ui, |ui| {
            ui.weak(if edited {
                "Edited practice pair"
            } else {
                "Original practice pair"
            });
            ui.label(format!(
                "{} · {} · {}",
                self.tested_form, self.protocol, self.origin
            ));
            if self.comparable {
                ui.strong("Comparable under the stated assumptions");
                if let Some(v) = &self.difference_b_minus_a {
                    ui.label(format!("B − A   {v}  ·  {}", self.a.unit));
                } else {
                    ui.label("B − A withheld. A bound gives no exact difference.");
                }
                ui.label(match self.same_side {
                    Some(true) => "Same side of cutoff",
                    Some(false) => "Opposite sides of cutoff",
                    None => "Cutoff agreement unresolved",
                });
            } else {
                ui.strong("Comparison withheld");
                for issue in &self.issues {
                    ui.label(issue);
                }
            }
            for (name, row) in [("A", &self.a), ("B", &self.b)] {
                if let (Some(v), Some(side)) = (&row.value, row.side) {
                    ui.label(format!(
                        "{name}   {} {v} {}  ·  {}",
                        row.relation,
                        row.unit,
                        side.label()
                    ));
                }
            }
            if let Some(rule) = self.a.cutoff {
                small(ui, rule);
            }
            if let Some(rule) = self.b.cutoff.filter(|r| Some(*r) != self.a.cutoff) {
                small(ui, rule);
            }
            small(ui, self.assumptions);
        });
    }
}

impl Comparison {
    pub(in super::super) fn show(&mut self, ui: &mut Ui) {
        appearance::sections(ui, "assay_view", "Compare", &mut self.view, &VIEWS);
        ui.add_space(6.);
        if self.view == 2 {
            self.worksheet.show(ui);
            return;
        }
        if self.view == 1 {
            self.evidence.show(ui);
            return;
        }
        small(ui, SCOPE);
        if appearance::sections(
            ui,
            "assay_examples",
            "Example",
            &mut self.example,
            &EXAMPLES,
        ) {
            self.pair = Pair::example(self.example);
        }
        ui.horizontal_wrapped(|ui| {
            if ui.button("Swap A and B").clicked() {
                self.pair.rows.swap(0, 1);
            }
            if ui.button("Restore example").clicked() {
                self.pair = Pair::example(self.example);
            }
        });
        small(
            ui,
            "Changing method clears that row. Enter final concentrations in µM.",
        );
        let [a, b] = &mut self.pair.rows;
        if ui.available_width() >= 620. {
            ui.columns(2, |cols| {
                a.show(&mut cols[0], "Method A");
                b.show(&mut cols[1], "Method B");
            });
        } else {
            a.show(ui, "Method A");
            b.show(ui, "Method B");
        }
        for (id, caption, index, options) in [
            ("material", "Material", &mut self.pair.form, &FORM[..]),
            (
                "conditions",
                "Protocol",
                &mut self.pair.protocol,
                &PROTOCOL[..],
            ),
            ("origin", "Origin", &mut self.pair.origin, &ORIGIN[..]),
        ] {
            ui.horizontal_wrapped(|ui| {
                let choices: Vec<_> = options.iter().copied().enumerate().collect();
                select(ui, id, 230., caption, index, &choices);
            });
        }
        ui.add_space(6.);
        self.pair.assess().show(ui, self.edited());
    }
}
