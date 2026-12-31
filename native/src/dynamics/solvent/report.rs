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
fn series(ui: &mut Ui, title: &str, v: &[f64], target: Option<f64>, times: &[f64]) {
    if v.is_empty() {
        return;
    }
    let mut t = crate::chart::Trace::new(title, v);
    t.target = target;
    t.times = Some(times);
    ui.strong(title);
    t.show(ui);
}
// Only an already restored, exact archive can be a return target. No implicit file access.
pub(super) fn matching_pose(src: &J, chem: &J, archive: &J) -> Option<usize> {
    for key in [
        "archive",
        "preparation",
        "ligand",
        "model",
        "output",
        "receptor",
    ] {
        if !links::digest(&src[key]) || src[key] != chem[key] {
            return None;
        }
    }
    for key in [
        "formula",
        "smiles",
        "histidines",
        "excluded",
        "charge",
        "graphToPose",
        "pose",
        "run",
        "rank",
        "score",
    ] {
        if src[key].is_null() || src[key] != chem[key] {
            return None;
        }
    }
    let r = &archive["review"];
    let n = count(&r["heavyAtoms"]);
    if !(2..=80).contains(&n) || list(&src["graphToPose"]).len()!=n { return None; }
    let mut map = list(&src["graphToPose"]).iter().map(J::as_u64).collect::<Option<Vec<_>>>()?;
    map.sort_unstable();
    if !map.into_iter().eq(0..n as u64)
        || archive["schema"] != "oxiranyl-mac-study/3" || archive["action"] != "dock"
        || !src["charge"].is_i64() || raw(&src["smiles"]).is_empty()
        || raw(&src["formula"]).is_empty() || src["formula"] != r["formula"]
        || src["archive"] != archive["archiveSHA256"]
        || src["output"] != archive["outputSHA256"]
        || src["ligand"] != r["ligandSHA256"]
        || src["receptor"] != r["receptorSHA256"]
        || src["model"] != r["modelSHA256"]
        || src["charge"] != r["charge"]
        || !src["histidines"].is_object() || src["excluded"] != r["excluded"]
        || src["smiles"] != r["smiles"]
        || src["graphToPose"] != r["topology"]["graphToPose"]
    {
        return None;
    }
    let i = list(&archive["poses"]).iter().position(|p| {
        p["id"] == src["pose"]
            && p["rank"] == src["rank"]
            && p["run"] == src["run"]
            && p["score"] == src["score"]
    })?;
    links::unique_pose(archive,&archive["poses"][i]).then_some(i)
}

pub(super) fn checked_pose(d: &J, archive: &J) -> Result<(usize,u64), &'static str> {
    let p=&d["plan"];
    let src=&d["startingPose"];
    if p["model"]!="docking" || !src.is_object() {
        return Err("Starting pose unavailable. A completed run is needed.");
    }
    if ["run","rank","formula","preparation"].iter().any(|&k| p[k].is_null() || p[k]!=src[k]) {
        return Err("Batch plan disagrees with its starting pose or preparation.");
    }
    if !links::digest(&src["archive"]) || src["archive"]!=archive["archiveSHA256"] {
        return Err("Reopen the original docking archive to check this link.");
    }
    let i=matching_pose(src,&d["chemistry"],archive)
        .ok_or("Pose, source hashes, chemical state or atom map could not be matched uniquely.")?;
    let mut attempts=list(&archive["attempts"]).iter().filter(|a|a["run"]==src["run"]);
    let error="No unique completed docking attempt and seed for this pose.";
    let attempt=attempts.next().ok_or(error)?;
    let seed=attempt["seed"].as_u64().ok_or(error)?;
    if attempts.next().is_some() || attempt["status"]!="complete" || seed==0 {
        return Err(error);
    }
    Ok((i,seed))
}
impl Study {
    pub(super) fn summary_ui(&mut self, ui: &mut Ui, jobs: &Jobs) {
        let d = &self.result;
        let p = &d["plan"];
        let info = &d["info"];
        let ps = num(&p["timestepFs"]) * 0.001;
        let runs = list(&d["runs"]);
        ui.heading("Run health");
        if let Some(schedule) = evidence::schedule(p) {
            let mut flags = Vec::new();
            for (idx, (temp, seed)) in schedule.iter().enumerate() {
                let status = if idx >= runs.len() {
                    "Missing"
                } else {
                    evidence::screen(d, idx)
                };
                if status != "Recorded" {
                    flags.push(format!("{temp} K · seed {seed} · {status}"));
                }
            }
            ui.label(format!(
                "{} observed of {} scheduled · {} need review",
                runs.len(),
                schedule.len(),
                flags.len()
            ));
            for note in flags {
                ui.strong(note);
            }
            muted(
                ui,
                "Complete diagnostics alone cannot establish equilibration.",
            );
        } else {
            ui.strong("Schedule unavailable · Descriptive results only");
        }
        let mut resume = false;
        let mut load_saved = false;
        ui.heading(plan_name(p));
        muted(
            ui,
            format!(
                "{}   ·   {} of {} complete    ·   {} sampling steps per run   ·   {}",
                raw(&d["key"]),
                d["leg"],
                total(p),
                p["steps"],
                resources::mode_name(p)
            ),
        );
        if d["chemistry"].is_object() {
            ui.collapsing("Prepared complex and docking source", |ui| {
                handoff::chemistry(ui, &d["chemistry"])
            });
        }
        if d["ablStart"].is_object() {
            let src = &d["ablStart"];
            let (run, rank) = (count(&src["run"]), count(&src["rank"]));
            if run > 0
                && rank > 0
                && ui
                    .add_enabled(
                        !self.link.return_blocked && self.session.is_none() && !jobs.busy(),
                        egui::Button::new(format!(
                            "Show 1IEP starting pose · run {run}, rank {rank}"
                        )),
                    )
                    .clicked()
            {
                self.return_abl = Some((run - 1, rank - 1));
            }
        }
        if d["startingPose"].is_object() {
            let src = &d["startingPose"];
            let archive = &jobs.custom;
            let check = checked_pose(d, archive);
            if let Ok((i,seed)) = check {
                let a = &archive["analysis"];
                ui.horizontal_wrapped(|ui| {
                    if ui
                        .add_enabled(
                            !self.link.return_blocked && !jobs.busy() && self.session.is_none(),
                            egui::Button::new("Show starting pose in Docking"),
                        )
                        .clicked()
                    {
                        self.return_pose =
                            Some((i, archive["archiveSHA256"].clone(), src["pose"].clone()));
                    }
                    muted(
                        ui,
                        format!(
                            "Docking seed {seed}   ·   rank {}   ·   original family F{} at {} Å",
                            src["rank"], a["rows"][i]["family"], a["cutoff"]
                        ),
                    );
                });
            } else if let Err(reason) = check {
                muted(ui,reason);
            }
        }
        if count(&d["leg"]) < total(p) {
            ui.group(|ui| {
                if let Some(minutes) = d["pausedAfterMinutes"].as_u64() {
                    if d["pauseReason"] == "thermal" {
                        ui.strong(
                            "Paused for thermal pressure. Let your Mac cool before resuming.",
                        );
                    } else {
                        ui.strong(format!("Progress saved after the {minutes} min timer"));
                    }
                    if count(&d["leg"]) > 0 {
                        load_saved = ui.button("View completed runs").clicked();
                    }
                }
                ui.label(format!(
                    "Paused at step {} of run {}",
                    d["step"],
                    count(&d["leg"]) + 1
                ));
                muted(
                    ui,
                    format!(
                        "{} K · first seed {} · {} mM NaCl · {} steps per equilibration stage",
                        p["temperatures"], p["seed"], p["salt"], p["equil"]
                    ),
                );
                muted(
                    ui,
                    "Resuming keeps the saved device. Start a new batch to change it.",
                );
                resources::timer(ui, &mut self.pause_minutes, &mut self.resume_ok);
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
                    "{}  ·  TIP3P  ·  {:.2} nm initial box  ·  {} fs  ·  {:.3} ps sampled per run",
                    raw(&info["field"]),
                    num(&info["boxNm"]),
                    p["timestepFs"],
                    num(&p["steps"]) * ps
                ),
            );
        }
        if p["hmr"] == true {
            ui.colored_label(
                crate::chart::ink(ui).threshold,
                "Experimental · 3 Da solute hydrogens. Kinetics may change.",
            );
        }
        let flagged = runs
            .iter()
            .enumerate()
            .filter(|(i, _)| evidence::screen(d, *i) != "Recorded")
            .count();
        if !runs.is_empty() {
            ui.add_space(6.);
            if flagged > 0 {
                ui.horizontal_wrapped(|ui| {
                    ui.colored_label(
                        crate::chart::ink(ui).threshold,
                        format!(
                            "Equilibration needs review   ·   {flagged} of {} runs",
                            runs.len()
                        ),
                    );
                    muted(ui, "Select a run below to inspect the reasons.");
                });
            } else {
                muted(ui,"No screening thresholds exceeded. Inspect traces before inferring equilibrium.");
            }
        }
        if load_saved {
            self.send(json!({"op":"load","key":d["key"]}));
        } else if resume {
            self.send(json!({"op":"resume","confirmed":true,"key":d["key"],
                             "pauseMinutes":self.pause_minutes}));
        }
        else if !runs.is_empty() {self.run_comparisons(ui);}
    }

    fn run_comparisons(&mut self,ui:&mut Ui) {
        let d=&self.result;
        let p=&d["plan"];
        let runs=list(&d["runs"]);
        let ps=num(&p["timestepFs"])*0.001;
        if !runs.is_empty() {
            if ui.button("Review sampling by run…").clicked() {
                self.sampling_field=0;
                self.page=10;
            }
            heading(ui, "Run comparison");
            if links::digest(&d["frameSource"]) {
                muted(ui,"The local loader checked saved frame headers against this batch, protocol, solute and grid. This does not authenticate an exported file.");
            } else {
                muted(ui,"Historical records · frame ownership unavailable. Check the original study before comparison.");
            }
            muted(ui,"Means over saved samples. Ligand heavy-atom RMSD uses the original pose after fitting protein Cα atoms.");
            let checked = sampling::checked_groups(d);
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
                        let reading = if matches!(k,"contacts"|"hb") {
                            checked.as_ref().and_then(|_| r["means"][k].as_f64())
                        } else if evidence::samples(p,r) {
                            let x=list(&r["traces"][k]);
                            Some(x.iter().map(num).sum::<f64>() / x.len() as f64).filter(|v|v.is_finite())
                        } else {None};
                        row.push(reading.map_or_else(|| "—".into(), |v| format!("{:.*}", n, v)));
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
            ui.collapsing("Between replicates and paired differences",|ui|{

            muted(ui,"Observed run means ± sample SD, including flagged runs. Shared seed labels do not establish matched starting states or independence. Differences are descriptive.");
            let Some(groups) = &checked else {
                muted(ui,"Comparison withheld. Check the run schedule, sample grid and contact totals.");
                return;
            };
            for group in list(groups) {
                ui.strong(format!("{} K   ·   {} / {} recorded   ·   {} clear   ·   {} for review",
                    group["temperature"],group["n"],group["planned"],list(&group["clearSeeds"]).len(),list(&group["reviewSeeds"]).len()));
                for (field,title) in [("reviewSeeds","Review"),("pendingSeeds","Pending"),("pairedSeeds","Shared")] {
                    let ids=list(&group[field]);
                    if !ids.is_empty(){muted(ui,format!("{title} seeds   ·   {}",ids.iter().map(J::to_string).collect::<Vec<_>>().join(", ")));}
                }
                if let Some(reason)=group["contrastWithheld"].as_str() {
                    muted(ui,format!("Temperature difference withheld · {reason}"));
                }
                if count(&group["n"])==0 {continue;}
                let v = &group["values"];
                ui.label(format!(
                    "RMSD {} Å    ·    contacts {}    ·    H bonds {}",
                    estimate(&v["rmsd"]),
                    estimate(&v["contacts"]),
                    estimate(&v["hb"])
                ));
                if count(&group["pairs"]) > 0 && group["contrastWithheld"].is_null() {
                    let delta = &group["delta"];
                    muted(ui,format!("Paired seeds {}   ·   Δ RMSD {} Å   ·   Δ contacts {}   ·   Δ H bonds {}",group["pairs"],estimate(&delta["rmsd"]),estimate(&delta["contacts"]),estimate(&delta["hb"])));
                }
            }

            });
            let r = &runs[self.diagnostic.min(runs.len() - 1)];
            heading(ui, &format!("Diagnostics   ·   {}", label(r)));
            let status = evidence::screen(d,self.diagnostic.min(runs.len()-1));
            let tail = &r["diagnostics"];
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 26.;
                metric(
                    ui,
                    "Mean − target",
                    tail["offsetK"].as_f64().map_or_else(|| "Unavailable".into(), |v| format!("{v:+.1} K")),
                );
                metric(
                    ui,
                    "Second half − first",
                    tail["halfChangeK"].as_f64().map_or_else(|| "Unavailable".into(), |v| format!("{v:+.1} K")),
                );
                if let (true, Some(change), Some(temp), Some(pressure)) = (
                    matches!(status,"Recorded"|"Review flags"),
                    tail["densityChangePct"].as_f64(),
                    tail["tailMeanK"].as_f64(),
                    tail["tailMeanBar"].as_f64(),
                ) {
                    metric(ui, "Late NPT density", format!("{change:+.2}%"));
                    metric(ui, "Late NPT mean", format!("{temp:.1} K"));
                    metric(ui, "Late NPT pressure", format!("{pressure:.1} bar"));
                } else {
                    metric(ui, "Late NPT", "Unavailable".into());
                }
            });
            match status {
                "Inconsistent diagnostics" => { ui.colored_label(ui.visuals().error_fg_color,
                    "Trace, protocol or warning mismatch. Withhold conclusions and check the original batch."); }
                "Incomplete diagnostics" => { ui.label("Incomplete diagnostics · missing readings cannot be reconstructed here."); }
                _ => {}
            }
            for reason in list(&tail["flags"]) {
                ui.colored_label(
                    crate::chart::ink(ui).threshold,
                    format!("•   {}", raw(reason)),
                );
            }
            muted(ui,"Temperature change compares equal sampling halves. Late NPT requires the final five scheduled readings. Reference lines mark targets.");
            ui.add_space(6.);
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
                if key.is_empty() && !evidence::samples(p,r) {
                    muted(ui, "Production charts withheld. Check the sample grid and physical readings.");
                    continue;
                }
                if !key.is_empty() {
                    if log.iter().filter(|f| f["phase"]==key).any(|f| !evidence::physical_reading(f) || !f["step"].is_u64()) {
                        muted(ui, "Chart withheld. Incomplete or invalid stage readings.");
                        continue;
                    }
                    let mut readings = log.iter().filter(|f| f["phase"] == key);
                    let Some(first) = readings.next() else {
                        muted(ui, "No saved readings for this stage.");
                        continue;
                    };
                    if readings.next().is_none() {
                        let start = if key == "NPT" { num(&p["equil"]) } else { 0. };
                        muted(ui, format!(
                            "One reading at {:.3} ps   ·   {:.1} K   ·   {:.1} bar   ·   {:.3} g/mL",
                            (num(&first["step"]) - start) * ps,
                            num(&first["kelvin"]), num(&first["bar"]), num(&first["density"])
                        ));
                        continue;
                    }
                }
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
                        let time = if key.is_empty() {
                            samples(&r["traces"]["ps"])
                        } else {
                            let start = if key == "NPT" { num(&p["equil"]) } else { 0. };
                            log.iter()
                                .filter(|f| f["phase"] == key)
                                .map(|f| (num(&f["step"]) - start) * ps)
                                .collect::<Vec<_>>()
                        };
                        series(&mut cols[j], name, &v, *target, &time);
                    }
                });
            }
            if evidence::samples(p,r) {
            for (k, title) in [
                ("rmsd", "Ligand RMSD · Å"),
                ("potential", "Box potential · kJ/mol"),
            ] {
                series(
                    ui,
                    title,
                    &list(&r["traces"][k]).iter().map(num).collect::<Vec<_>>(),
                    None,
                    &samples(&r["traces"]["ps"]),
                );
            }
            }
            muted(ui,"Exploratory. Samples within each trace are correlated. These readings cannot establish equilibrium or binding affinity.");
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
        if !replicates::valid_records(d) {
            ui.label("Contact ranking unavailable. Check the run order, sampling grid and contact records.");
            return;
        }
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
            muted(ui,format!("0 to {:.3} ps from left to right. Hover to inspect a sample. Click a row to select it.",num(&d["plan"]["steps"])*num(&d["plan"]["timestepFs"])*0.001));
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
        let wide = ui.available_width() >= 2. * (150. + 91. * runs.len() as f32);
        let mut inspect = false;
        let mut grid = |ui: &mut Ui, selected: &mut String, ex: &mut Explore| {
            heading(ui, "Fraction of samples");
            ui.horizontal_wrapped(|ui| {
                ui.add(
                    egui::TextEdit::singleline(&mut ex.residue_filter)
                        .hint_text("Find residue or number")
                        .desired_width(176.),
                );
                ui.checkbox(&mut ex.active_only, "Hide zero rows");
                ui.checkbox(&mut ex.top_only, "Top five")
                    .on_hover_text("Top five nonzero residues in any run, including ties");
            });
            ui.horizontal_wrapped(|ui| {
                if ui.button("Inspect residue").clicked() {
                    inspect = true;
                }
                muted(ui, "Outlined cells lead each run. Click a heading to sort.");
            });
            let (mut ranked, maxima, cutoffs) = inspector::ranking(keys, runs, bit);
            if let Some(col) = ex.rank.filter(|i| *i < runs.len()) {
                ranked.sort_by_key(|(_, hits)| {
                    if ex.ascending {
                        hits[col]
                    } else {
                        n - hits[col]
                    }
                });
            }
            if ex.rank.is_some() && ui.small_button("Restore residue order").clicked() {
                ex.rank = None;
            }
            let query = ex.residue_filter.trim().to_uppercase();
            let mut matching = 0;
            egui::ScrollArea::both()
                .id_salt("residue-map")
                .max_height(if wide { 440. } else { 210. })
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    egui::Grid::new("fp").spacing([6., 3.]).show(ui, |ui| {
                        ui.strong("Residue");
                        for (i, r) in runs.iter().enumerate() {
                            let active = ex.rank == Some(i);
                            let arrow = if !active {
                                ""
                            } else if ex.ascending {
                                " ↑"
                            } else {
                                " ↓"
                            };
                            let caption =
                                format!("{} K{arrow}\nseed {}", r["temperature"], r["seed"]);
                            if ui
                                .add_sized([84., 40.], egui::SelectableLabel::new(active, caption))
                                .clicked()
                            {
                                ex.ascending = active && !ex.ascending;
                                ex.rank = Some(i);
                            }
                        }
                        ui.end_row();
                        for (k, values) in ranked {
                            if !named(d, k).to_uppercase().contains(&query)
                                || (ex.active_only && values.iter().all(|h| *h == 0))
                                || (ex.top_only
                                    && !values.iter().zip(&cutoffs).any(|(h, c)| *h > 0 && h >= c))
                            {
                                continue;
                            }
                            matching += 1;
                            if ui
                                .selectable_label(
                                    *selected == k,
                                    format!("{}  {k}", raw(&d["names"][k])),
                                )
                                .clicked()
                            {
                                *selected = k.to_string();
                                inspect = true;
                            }
                            for (slot, hits) in values.into_iter().enumerate() {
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
                                let button = if hits > 0 && hits == maxima[slot] {
                                    button.stroke(egui::Stroke::new(
                                        1.3_f32,
                                        crate::chart::ink(ui).primary,
                                    ))
                                } else {
                                    button
                                };
                                let b = ui
                                    .add_sized([84., 26.], button)
                                    .on_hover_text(format!("{hits}/{n} recorded samples"));
                                if b.clicked() {
                                    *selected = k.to_owned();
                                    self.diagnostic = slot;
                                }
                            }
                            ui.end_row();
                        }
                    });
                });

            if matching == 0 {
                muted(ui, "No matching residues.");
            }
        };
        let mut detail = |ui: &mut Ui,
                      selected: &str,
                      ex: &mut Explore,
                      page: &mut usize,
                      playback: &mut Playback| {
            let k = selected;

            ex.sync(d, k);
            ui.add_space(8.);
            ui.horizontal_wrapped(|ui| {
                if ui.button("Review contact sampling…").clicked() {
                    self.sampling_field=6;
                    *page=10;
                }
                if ui.button("Inspect in 3D").clicked() {
                    *page = 4;
                }
                if !ex.triple.is_empty() && ui.button("Follow H geometry").clicked() {
                    ex.graph = Graph::Geometry;
                    ex.show_bond = true;
                    ex.labels = true;
                    ex.cursor = Some(playback.sample[playback.frame]);
                    *page = 4;
                }
                muted(ui, "Click a timeline to inspect that sample.");
            });
            heading(
                ui,
                &format!(
                    "{}   {k}    ·    interaction fingerprint",
                    raw(&d["names"][k])
                ),
            );
            if !replicates::show(ui,d,k,bit) {
                return;
            }
            muted(ui, "Early and late use equal halves of the full grid including sample 1. An odd middle sample is omitted. Δ is late minus early in percentage points.");
            for (slot, r) in runs.iter().enumerate() {
                let row = &r["fp"][k];
                let missing = vec![J::Null; n];
                let bins = if row["bins"].is_array() {
                    list(&row["bins"])
                } else {
                    &missing[..]
                };
                let (early,late) = replicates::halves(bins, bit);
                let hits = bins.iter().filter(|v| on(v)).count();
                let changes = bins.windows(2).filter(|w| on(&w[0]) != on(&w[1])).count();
                ui.add_space(6.);
                ui.horizontal_wrapped(|ui| {
                    ui.strong(label(r));
                    ui.monospace(format!(
                        "{hits}/{n}    {:.1}%",
                        100. * hits as f64 / n as f64
                    ));
                    muted(ui, format!("{changes} switches"));
                    muted(ui, evidence::screen(d,slot));
                    if changes > 0 && ui.small_button("First switch").clicked() {
                        if let Some(j) = bins.windows(2).position(|w| on(&w[0]) != on(&w[1])) {
                            choose_run(playback, slot);
                            ex.cursor = Some(j + 1);
                            playback.play = false;
                            *page = 4;
                            if bit == 8 && !ex.triple.is_empty() {
                                ex.graph = Graph::Geometry;
                                ex.show_bond = true;
                            }
                        }
                    }
                });
                muted(ui, format!("Early {early:.1}%   ·   Late {late:.1}%   ·   Δ {:+.1} pp", late-early));
                let (rect, response) = ui.allocate_exact_size(
                    egui::vec2(ui.available_width(), 18.),
                    egui::Sense::click(),
                );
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
                    if response.clicked() {
                        choose_run(playback, slot);
                        ex.cursor = Some(i);
                        playback.play = false;
                        *page = 4;
                        if bit == 8 && !ex.triple.is_empty() {
                            ex.graph = Graph::Geometry;
                            ex.show_bond = true;
                        }
                    }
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
                        if ui
                            .selectable_label(
                                ex.triple == *name,
                                format!("{name}    ·    {}/{n}", list(indices).len()),
                            )
                            .on_hover_text("Follow this donor, hydrogen and acceptor in both views")
                            .clicked()
                        {
                            ex.triple = name.clone();
                            ex.show_bond = true;
                        }
                    }
                }
            }
            muted(ui,"The first bin is the end of NPT preparation. A switch is a change between saved samples.");
            egui::CollapsingHeader::new("Advanced · Direct pair energies · kJ/mol").default_open(false).show(ui,|ui|{
            muted(ui,"Means over every sample for the selected residue against the ligand. Isolated Coulomb and Lennard-Jones terms omit solvent, periodic images, PME and entropy. They cannot establish affinity.");
            let rows=runs.iter().map(|r|{
                let energy=&r["pairMeans"][k];
                let show=|i:usize|energy[i].as_f64().map(|v|format!("{v:.2}")).unwrap_or("—".to_string());
                vec![label(r),show(0),show(1)]
            }).collect::<Vec<_>>();
            crate::table::show(ui,"pair-means",&["Run","Coulomb","Lennard-Jones"],&rows,None);
        });
        };
        ui.add_space(8.);
        if wide {
            ui.columns(2, |cols| {
                grid(&mut cols[0], &mut self.selected, &mut self.explore);
                detail(
                    &mut cols[1],
                    &self.selected,
                    &mut self.explore,
                    &mut self.page,
                    &mut self.playback,
                );
            });
        } else {
            grid(ui, &mut self.selected, &mut self.explore);
            detail(
                ui,
                &self.selected,
                &mut self.explore,
                &mut self.page,
                &mut self.playback,
            );
        }
        if inspect {
            self.open_inspector();
        }
    }
}
pub(super) fn choose_run(playback: &mut Playback, slot: usize) {
    if !playback.ids.contains(&slot) {
        playback.choice[0] = slot;
    }
}

#[test]
fn return_to_docking_checks_provenance_chemistry_and_pose() {
    let digest = "e".repeat(64);
    let src = json!({"archive":digest,"model":digest,"output":digest,"receptor":digest,"preparation":digest,
        "ligand":digest,"excluded":[],"histidines":{},"formula":"CH4O","smiles":"CO","charge":0,"graphToPose":[0,1],"run":2,"rank":1,"pose":"2.1","score":-1.1});
    let mut a = json!({"action":"dock","schema":"oxiranyl-mac-study/3","archiveSHA256":digest,"outputSHA256":digest,"review":{"modelSHA256":digest,
        "receptorSHA256":digest,"ligandSHA256":digest,"excluded":[],"formula":"CH4O","heavyAtoms":2,"smiles":"CO","charge":0,"topology":{"graphToPose":[0,1]}},
        "poses":[{},{"id":"2.1","run":2,"rank":1,"score":-1.1}]});
    assert_eq!(matching_pose(&src, &src, &a), Some(1));
    for field in [
        "preparation",
        "pose",
        "receptor",
        "ligand",
        "run",
        "score",
        "charge",
        "graphToPose",
    ] {
        let mut changed = src.clone();
        changed[field] = J::Null;
        assert_eq!(matching_pose(&src, &changed, &a), None);
    }
    let mut d = json!({"startingPose":src,"chemistry":src,"plan":{"model":"docking","run":2,"rank":1,"formula":"CH4O","preparation":digest}});
    a["attempts"]=json!([{"run":1,"status":"failed"},{"run":2,"status":"complete","seed":1702}]);
    assert_eq!(checked_pose(&d,&a),Ok((1,1702)));
    let evidence=evidence::index(&d,&a);
    assert_eq!(evidence["source"]["dockingSeed"],1702);
    assert_eq!(evidence["source"]["matched"],true);
    assert_eq!(evidence["source"]["preparationRecord"]["archive"],digest);
    assert_eq!(evidence::index(&d,&J::Null)["source"]["matched"],false);
    for key in ["run","rank","formula","preparation"] {
        let mut wrong=d.clone();
        wrong["plan"][key]=J::Null;
        assert!(checked_pose(&wrong,&a).is_err());
    }
    let mut duplicate=a.clone();
    duplicate["poses"][0]=json!({"id":"2.1","rank":2,"run":2});
    assert!(checked_pose(&d,&duplicate).is_err());
    duplicate["poses"][0]=json!({"id":"other","rank":1,"run":2});
    assert!(checked_pose(&d,&duplicate).is_err());
    for attempts in [json!([]),json!([{"run":2,"status":"failed","seed":1702}]),
        json!([{"run":2,"status":"complete","seed":1702},{"run":2}])] {
        let mut invalid=a.clone();
        invalid["attempts"]=attempts;
        assert!(checked_pose(&d,&invalid).is_err());
    }
    for invalid in [json!([0,0]),json!([1,2]),json!([0]),json!([0,1.5])] {
        a["review"]["topology"]["graphToPose"]=invalid.clone();
        d["startingPose"]["graphToPose"]=invalid.clone();
        d["chemistry"]["graphToPose"]=invalid;
        assert!(checked_pose(&d,&a).is_err());
    }
    a["review"]["topology"]["graphToPose"] = json!([1, 0]);
    assert_eq!(matching_pose(&src, &src, &a), None);
}
