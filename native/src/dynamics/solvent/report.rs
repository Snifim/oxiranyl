use super::*;

fn estimate(d: &J) -> String {
    if !d["mean"].is_number() {
        return "—".into();
    }
    if let Some(sd) = d["sd"].as_f64() {
        format!("{:.3} ± {sd:.3}", num(&d["mean"]))
    } else {
        format!("{:.3}", num(&d["mean"]))
    }
}
fn series(ui: &mut Ui, title: &str, v: &[f64], target: Option<f64>) {
    if v.is_empty() {
        return;
    }
    let mut t = crate::chart::Trace::new(title, v);
    t.target = target;
    ui.strong(title);
    t.show(ui);
}
impl Study {
    pub(super) fn summary_ui(&mut self, ui: &mut Ui, jobs: &Jobs) {
        let d = &self.result;
        let p = &d["plan"];
        let info = &d["info"];
        let runs = list(&d["runs"]);
        let mut resume = false;
        ui.heading(plan_name(p));
        muted(
            ui,
            format!(
                "{}   ·   {} of {} complete    ·   {} steps per run",
                raw(&d["key"]),
                d["leg"],
                total(p),
                p["steps"]
            ),
        );
        if count(&d["leg"]) < total(p) {
            ui.group(|ui| {
                ui.label(format!("Paused at step {} of the current run", d["step"]));
                muted(
                    ui,
                    format!(
                        "{} K · first seed {} · {} mM NaCl · {} steps per equilibration stage",
                        p["temperatures"], p["seed"], p["salt"], p["equil"]
                    ),
                );
                ui.checkbox(&mut self.resume_ok, "Authorize remaining runs");
                resume = ui
                    .add_enabled(
                        self.resume_ok && !jobs.busy(),
                        egui::Button::new("Resume batch"),
                    )
                    .clicked();
            });
        }
        if info.is_object() {
            ui.label(format!(
                "{} particles    ·    {} waters    ·    {} Na⁺    ·    {} Cl⁻    ·    PME",
                info["particles"], info["water"], info["sodium"], info["chloride"]
            ));
            muted(
                ui,
                format!(
                    "{}  ·  TIP3P  ·  {:.2} nm initial box  ·  1 fs  ·  {:.3} ps sampled per run",
                    raw(&info["field"]),
                    num(&info["boxNm"]),
                    num(&p["steps"]) * 0.001
                ),
            );
        }
        if count(&p["equil"]) < 50000
            || runs.iter().any(|r| {
                (num(&r["means"]["kelvin"]) - num(&r["temperature"])).abs() > 5.
                    || num(&r["diagnostics"]["densityChangePct"]).abs() > 2.
            })
        {
            ui.group(|ui|{ui.colored_label(ui.visuals().warn_fg_color,"Equilibration needs review");muted(ui,"Short preparation, temperature offset above 5 K or late density change above 2%. Inspect trends before drawing conclusions.");});
        }
        if !runs.is_empty() {
            heading(ui, "Run comparison");
            muted(ui,"Means over saved samples. Ligand heavy-atom RMSD uses the original pose after fitting protein Cα atoms.");
            let rows = runs
                .iter()
                .map(|r| {
                    let mut row = vec![label(r)];
                    for (k, n) in [
                        ("rmsd", 3),
                        ("kelvin", 1),
                        ("bar", 1),
                        ("density", 3),
                        ("potential", 1),
                        ("contacts", 1),
                        ("hb", 1),
                    ] {
                        row.push(format!("{:.*}", n, scale(&r["means"], k)));
                    }
                    row
                })
                .collect::<Vec<_>>();
            crate::table::show(
                ui,
                "leg_table",
                &[
                    "Target / seed",
                    "RMSD · Å",
                    "Measured K",
                    "bar",
                    "g/mL",
                    "Potential · kJ/mol",
                    "Contacts",
                    "H bonds¹",
                ],
                &rows,
                Some(&mut self.diagnostic),
            );
            muted(ui,"¹ Mean residues with qualifying hydrogen geometry. Potential covers the entire water box.");
            heading(ui, "Between replicates");
            muted(ui,"Mean ± sample SD of run means. Paired changes subtract the first temperature at each shared seed.");
            for group in list(&d["summary"]) {
                let v = &group["values"];
                ui.label(format!(
                    "{} K    ·    n = {}    ·    RMSD {} Å    ·    contacts {}    ·    H bonds {}",
                    group["temperature"],
                    group["n"],
                    estimate(&v["rmsd"]),
                    estimate(&v["contacts"]),
                    estimate(&v["hb"])
                ));
                if count(&group["pairs"]) > 0 {
                    let delta = &group["delta"];
                    muted(ui,format!("Paired seeds {}   ·   Δ RMSD {} Å   ·   Δ contacts {}   ·   Δ H bonds {}",group["pairs"],estimate(&delta["rmsd"]),estimate(&delta["contacts"]),estimate(&delta["hb"])));
                }
            }
            let r = &runs[self.diagnostic.min(runs.len() - 1)];
            heading(ui, &format!("Diagnostics   ·   {}", label(r)));
            muted(ui,"Select a row above. Each chart shows saved samples in order. The horizontal line marks the target.");
            let tail = &r["diagnostics"];
            muted(ui,format!("Last five NPT readings   ·   mean {:.1} K   ·   mean {:.1} bar   ·   density change {:+.2}%",num(&tail["tailMeanK"]),num(&tail["tailMeanBar"]),num(&tail["densityChangePct"])));
            let log = list(&d["log"])
                .iter()
                .filter(|f| count(&f["leg"]) == self.diagnostic)
                .collect::<Vec<_>>();
            for (phase, key) in [
                ("Fixed volume", "NVT"),
                ("Fixed pressure", "NPT"),
                ("Sampling", ""),
            ] {
                ui.strong(phase);
                ui.columns(3, |cols| {
                    for (j, (k, name, target)) in [
                        ("kelvin", "Temperature · K", Some(num(&r["temperature"]))),
                        (
                            "bar",
                            "Pressure · bar",
                            if key == "NVT" { None } else { Some(1.) },
                        ),
                        ("density", "Density · g/mL", None),
                    ]
                    .iter()
                    .enumerate()
                    {
                        let v: Vec<_> = if key.is_empty() {
                            list(&r["traces"][*k]).iter().map(num).collect()
                        } else {
                            log.iter()
                                .filter(|f| f["phase"] == key)
                                .map(|f| num(&f[*k]))
                                .collect()
                        };
                        series(&mut cols[j], name, &v, *target);
                    }
                });
            }
            for (k, title) in [
                ("rmsd", "Ligand RMSD · Å"),
                ("potential", "Box potential · kJ/mol"),
            ] {
                series(
                    ui,
                    title,
                    &list(&r["traces"][k]).iter().map(num).collect::<Vec<_>>(),
                    None,
                );
            }
            muted(ui,"Exploratory. Samples within each trace are correlated. These readings cannot establish equilibrium or binding affinity.");
        }
        if resume {
            self.send(json!({"op":"resume","confirmed":true,"key":d["key"]}));
        }
    }

    pub(super) fn contacts_ui(&mut self, ui: &mut Ui) {
        let d = &self.result;
        ui.heading("Residue contacts");
        ui.horizontal_wrapped(|ui| {
            for (bit, name) in [
                (1, "Any ≤4 Å"),
                (2, "Polar"),
                (4, "Packing"),
                (8, "H geometry"),
            ] {
                ui.selectable_value(&mut self.bit, bit, name);
            }
        });
        muted(
            ui,
            match self.bit {
                2 => "N/O pairs within 3.5 Å. Polarity alone cannot establish a hydrogen bond.",
                4 => "Carbon or sulfur pairs within 4 Å. This is a proximity filter.",
                8 => "Explicit H candidates · D–A 2–3.5 Å · H–A ≤2.5 Å · angle ≥120°.",
                _ => "Any heavy pair within 4 Å. Each residue counts once per sample.",
            },
        );
        let runs = list(&d["runs"]);
        let keys = list(&d["residues"]);
        if keys.is_empty() {
            ui.label("No residue within 4 Å at any sampled time.");
            return;
        }
        let n = count(&d["plan"]["intervals"]) + 1;
        let bit = self.bit;
        let on = |v: &J| count(v) as u8 & bit != 0;
        ui.collapsing("Time heatmap · all residues",|ui|{
            ui.horizontal_wrapped(|ui|{
                for (idx,run) in runs.iter().enumerate(){
                    ui.selectable_value(&mut self.diagnostic,idx,label(run));
                }
            });
            let run=&runs[self.diagnostic.min(runs.len()-1)];
            muted(ui,format!("0 to {:.3} ps from left to right. Hover to inspect a sample. Click a row to select it.",num(&d["plan"]["steps"])*0.001));
            egui::ScrollArea::vertical().id_salt("time-heat").max_height(280.).show(ui,|ui|{
                for key in keys{
                    let k=raw(key);
                    ui.horizontal(|ui|{
                        if ui.add_sized([100.,22.],egui::SelectableLabel::new(self.selected==k,format!("{} {k}",raw(&d["names"][k])))).clicked(){self.selected=k.into();}
                        let (rect,response)=ui.allocate_exact_size(egui::vec2(ui.available_width().max(1.),18.),egui::Sense::click());
                        if !ui.is_rect_visible(rect){return}
                        ui.painter().rect_filled(rect,3.,ui.visuals().faint_bg_color);
                        let bins=list(&run["fp"][k]["bins"]);
                        let w=rect.width()/n as f32;
                        for (i,v) in bins.iter().enumerate(){
                            if on(v){
                                let cell=egui::Rect::from_min_size(rect.min+egui::vec2(w*i as f32,0.),egui::vec2(w,rect.height()));
                                ui.painter().rect_filled(cell,0.,crate::chart::ink(ui).second);
                            }
                        }
                        if response.clicked(){self.selected=k.into();}
                        if let Some(pos)=response.hover_pos(){
                            let idx=(((pos.x-rect.left())/w) as usize).min(n-1);
                            response.on_hover_text(format!("{k}    {:.3} ps    {}",num(&run["traces"]["ps"][idx]),if bins.get(idx).is_some_and(on){"Present"}else{"Absent"}));
                        }
                    });
                }
            });
        });
        heading(ui, "Fraction of samples");
        muted(ui,"Choose a residue to follow its timeline. Empty cells are zero. Stronger color means higher occupancy.");
        egui::ScrollArea::both()
            .id_salt("residue-map")
            .max_height(260.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                egui::Grid::new("fp").spacing([6., 3.]).show(ui, |ui| {
                    ui.strong("Residue");
                    for r in runs {
                        ui.strong(label(r));
                    }
                    ui.end_row();
                    for key in keys {
                        let k = raw(key);
                        if ui
                            .selectable_label(
                                self.selected == k,
                                format!("{}  {k}", raw(&d["names"][k])),
                            )
                            .clicked()
                        {
                            self.selected = k.to_string();
                        }
                        for r in runs {
                            let hits = list(&r["fp"][k]["bins"]).iter().filter(|x| on(x)).count();
                            let frac = hits as f32 / n as f32;
                            let bg = crate::chart::ink(ui)
                                .second
                                .gamma_multiply(0.05 + frac * 0.43);
                            let button = egui::Button::new(if hits == 0 {
                                "—".into()
                            } else {
                                format!("{:.1}%", frac * 100.)
                            })
                            .fill(bg);
                            let b = ui
                                .add_sized([128., 25.], button)
                                .on_hover_text(format!("{hits}/{n} recorded samples"));
                            if b.clicked() {
                                self.selected = k.to_owned();
                            }
                        }
                        ui.end_row();
                    }
                });
            });
        let k = self.selected.as_str();
        heading(
            ui,
            &format!(
                "{}   {k}    ·    interaction fingerprint",
                raw(&d["names"][k])
            ),
        );
        for r in runs {
            let row = &r["fp"][k];
            let bins = list(&row["bins"]);
            let hits = bins.iter().filter(|v| on(v)).count();
            let changes = bins.windows(2).filter(|w| on(&w[0]) != on(&w[1])).count();
            ui.label(format!(
                "{}     {hits}/{n}     ·     {changes} switches",
                label(r)
            ));
            let (rect, response) =
                ui.allocate_exact_size(egui::vec2(ui.available_width(), 18.), egui::Sense::hover());
            ui.painter()
                .rect_filled(rect, 4., ui.visuals().faint_bg_color);
            let width = rect.width() / n as f32;
            for (i, x) in bins.iter().enumerate() {
                if on(x) {
                    let pos = rect.min + egui::vec2(width * i as f32, 0.);
                    ui.painter().rect_filled(
                        egui::Rect::from_min_size(pos, egui::vec2(width, 18.)),
                        1.,
                        crate::chart::ink(ui).second,
                    );
                }
            }
            if let Some(pos) = response.hover_pos() {
                let i = (((pos.x - rect.left()) / width) as usize).min(n - 1);
                response.on_hover_text(format!(
                    "{:.3} ps   ·   {}",
                    num(&r["traces"]["ps"][i]),
                    if bins.get(i).is_some_and(on) {
                        "Present"
                    } else {
                        "Absent"
                    }
                ));
            }
            if let Some(map) = row["triples"].as_object() {
                for (name, indices) in map {
                    muted(
                        ui,
                        format!("{name}     {}/{n} H geometry", list(indices).len()),
                    );
                }
            }
        }
        muted(ui,"The first bin is the end of NPT preparation. A switch is a change between saved samples.");
    }
}
