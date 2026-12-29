//! Receptor-frame agreement and diagnostic history for one exact project state.
use super::*;

fn pose(ui: &mut Ui, job: &mut J, s: &J, id: &J, key: &J, label: &str) {
    let valid = list(&s["archives"]).iter().any(|a| {
        a["id"] == *id
            && list(&a["poses"])
                .iter()
                .any(|p| p["id"] == *key && !key.is_null())
    });
    if ui.add_enabled(valid, egui::Button::new(label)).clicked() {
        *job = json!({"op":"pose","state":s["state"],"id":id,"pose":key});
    }
}

fn pair(ui: &mut Ui, s: &J, p: &J, job: &mut J) {
    let heading = format!(
        "Starts {} and {}   ·   {} of {} seeds paired",
        p["startA"], p["startB"], p["paired"], p["planned"]
    );
    ui.collapsing(heading,|ui|{
        ui.weak(format!("Study {} compared with {}",short(&p["a"]),short(&p["b"])));
        ui.weak("Open pose by comparison · start · run.rank · study");
        for row in list(&p["rows"]) {
            ui.push_id(row["seed"].as_u64(), |ui| {
                ui.separator();
                ui.label(format!("Seed {}    ·    {} and {} poses",row["seed"],row["countA"],row["countB"]));
                if !row["leader"].is_number() {
                    ui.weak("No paired coordinates. Check the search statuses.");
                    return;
                }
                if row["firstA"].is_number() {
                    ui.label(format!("To the shared reference, in start order    ·    First {} / {} Å    ·    Closest pair {} / {} Å    ·    Independent best {} / {} Å",
                        number(&row["firstA"]),number(&row["firstB"]),number(&row["closestA"]),number(&row["closestB"]),number(&row["bestA"]),number(&row["bestB"])));
                }
                for (name,metric,left,right) in [
                    ("Rank one","leader","leaderA","leaderB"),
                    ("Closest","minimum","poseA","poseB"),
                ] {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(format!("{name}   {} Å",number(&row[metric])));
                        for (side,key,seed) in [("a",left,"startA"),("b",right,"startB")] {
                            pose(ui,job,s,&p[side],&row[key],&format!("{} · {} · {} · {}", name,p[seed],val(&row[key]),short(&p[side])));
                        }
                    });
                }
            });
        }
    });
    if p["reference"].is_string() {
        ui.weak(format!("Of {} closest pairs within 2 Å, both recover the shared reference in {} and both miss in {}. Reference independence unverified.",p["any"],p["jointRecovery"],p["closestMiss"]));
    }
    if p["sharedMiss"].as_u64().unwrap_or(0) > 0 {
        ui.strong(format!(
            "Both leaders miss the reference despite agreeing in {} paired searches",
            p["sharedMiss"]
        ));
    }
    ui.label(format!(
        "Within 2 Å    ·    Rank one {}    ·    Any rank {}    ·    {} planned seeds",
        p["top"], p["any"], p["planned"]
    ));
}

pub(super) fn show(ui: &mut Ui, s: &J, job: &mut J) {
    let e = &s["evidence"];
    if !e.is_object() {
        return;
    }
    let g = &e["agreement"];
    let md = &e["md"];
    ui.add_space(6.);
    if !list(&e["actions"]).is_empty() {
        ui.strong("Review next");
        for a in list(&e["actions"]) {
            ui.label(format!("•  {}", val(a)));
        }
    }
    let d=&e["decisions"];
    if s["bbb"].is_object(){
        ui.strong("Saved BBB support");
        ui.label(format!("{} · {}",val(&d["fit"]),val(&d["domain"])));
        ui.weak("Similarity alone cannot establish independence or brain exposure.");
    }
    if e["primary"].is_number() {
        ui.label(format!("{} · {} paired · {} excluded",val(&d["activity"]),d["paired"],d["excluded"]));
        ui.weak(format!(
            "{} primary observations for this state in the selected assay context",
            e["primary"]
        ));
    }
    if !list(&s["archives"]).is_empty() {
        ui.add_space(6.);
        if !list(&e["recovery"]).is_empty() {
            ui.strong("Reference recovery by search");
            ui.weak("2 Å cutoff · compare the leader with the nearest returned pose. A miss does not isolate a cause. Check reference provenance separately.");
            for r in list(&e["recovery"]) {
                ui.push_id(val(&r["archive"]), |ui| {
                    ui.collapsing(format!("Start {} · {} of {} first · {} lower only",r["start"],r["top"],r["planned"],r["lower"]),|ui|{
                        ui.weak(format!("Study {} · reference {} · {} misses · {} missing",short(&r["archive"]),short(&r["reference"]),r["misses"],r["missing"]));
                        for row in list(&r["rows"]) {
                            ui.push_id(row["run"].as_u64(), |ui| {
                                ui.label(format!("Seed {} · {}",row["seed"],val(&row["outcome"])));
                                if let Some(d)=row["leaderRmsd"].as_f64(){
                                    pose(ui,job,s,&r["archive"],&row["leader"],&format!("First {} · {d:.3} Å",val(&row["leader"])));
                                    if row["best"]!=row["leader"]{
                                        if let Some(b)=row["bestRmsd"].as_f64(){
                                            pose(ui,job,s,&r["archive"],&row["best"],&format!("Nearest {} · {b:.3} Å",val(&row["best"])));
                                        }
                                    }
                                } else {ui.weak(val(&row["status"]));}
                            });
                        }
                    });
                });
            }
        }
        ui.strong("Agreement across starting conformations");
        ui.label(format!(
            "{} distinct search inputs    ·    {} protocol groups    ·    {} comparisons",
            g["inputs"],
            g["groups"],
            list(&g["pairs"]).len()
        ));
        if !list(&g["pairs"]).is_empty() {
            ui.weak("Symmetry-aware heavy-atom RMSD in the receptor frame, without fitting. Any rank takes the closest pair and depends on pose count. Agreement can include shared errors.");
            for (i, p) in list(&g["pairs"]).iter().enumerate() {
                ui.push_id(i, |ui| pair(ui, s, p, job));
            }
        }
        ui.label(format!("{} raw schedule entries · {} unique planned · {} completed once · {} withheld for history",
                         g["raw"],g["planned"],g["finished"],g["held"]));
        for h in list(&g["histories"]) {
            if list(&h["ids"]).len()>1 {
                ui.label(format!("Studies {} · {}",list(&h["ids"]).iter().map(short).collect::<Vec<_>>().join(", "),val(&h["reason"])));
                if h["representative"].is_string() {
                    ui.weak(format!("Counted once from {}",short(&h["representative"])));
                }
            }
        }
        ui.collapsing("Inspect pose proximity", |ui| {
            ui.weak("Closest modeled heavy atoms and residues within 4 Å. Pose atom numbering. Proximity alone cannot establish bonds or clashes.");
            for a in list(&s["archives"]) {
                ui.push_id(val(&a["id"]), |ui|{
                    ui.strong(format!("Start {} · study {}",a["embeddingSeed"],short(&a["id"])));
                    if list(&a["poses"]).is_empty() { ui.weak("No returned poses"); }
                    for p in list(&a["poses"]) {
                        let v=&p["proximity"];
                        ui.horizontal_wrapped(|ui|{
                            pose(ui,job,s,&a["id"],&p["id"],&format!("Pose {}",val(&p["id"])));
                            if let Some(d)=v["nearest"].as_f64(){
                                ui.label(format!("{} ↔ {}  ·  {d:.3} Å  ·  {} residues",val(&v["protein"]),val(&v["ligand"]),v["residues"]));
                            }else{ui.weak("Unavailable");}
                        });
                    }
                });
            }
        });
        for w in list(&g["withheld"]) {
            ui.label(format!(
                "Starts {} and {} withheld    ·    {}",
                w["startA"],
                w["startB"],
                val(&w["reason"])
            ));
        }
        if g["groups"].as_u64().unwrap_or(0) > 1 {
            ui.weak("Different receptor, box, search or software settings stay separate.");
        }
    }
    if !list(&md["batches"]).is_empty() {
        ui.add_space(6.);
        ui.strong(format!(
            "Linked dynamics    ·    {} of {} batches need review",
            md["review"],
            list(&md["batches"]).len()
        ));
        ui.weak("A saved revision is another view of a batch. Recorded diagnostics alone cannot establish equilibration.");
        for b in list(&md["batches"]) {
            ui.horizontal_wrapped(|ui| {
                pose(ui, job, s, &b["archive"], &b["pose"], "Open source pose");
                ui.label(format!(
                    "{}   ·   {} saved views   ·   {}",
                    short(&b["id"]),
                    b["views"],
                    val(&b["status"])
                ));
            });
            let coverage=list(&b["coverage"]).iter().map(|c|format!("{} K × {}",c["temperature"],c["seeds"])).collect::<Vec<_>>().join(" · ");
            ui.weak(format!("Distinct unflagged seeds · first saved view · {coverage}"));
            if b["repeatCoverage"]!=true { ui.label("Repeat coverage unresolved"); }
            if let Some(issues) = b["issues"].as_object() {
                for issue in issues.keys() {
                    ui.label(issue);
                }
            }
        }
    }
}

#[test]
fn closest_pair_buttons_retain_study_and_rank() {
    for width in [310., 900.] {
        let mut panel = crate::ui_test::Panel::new(width);
        let mut job = J::Null;
        let state = json!({"state":"test","archives":[{"id":"alpha","poses":[{"id":"1.1"},{"id":"1.2"}]},
            {"id":"beta","poses":[{"id":"1.1"},{"id":"1.2"}]}]});
        let comparison = json!({"a":"alpha","b":"beta","startA":1700,"startB":1701,"paired":1,"planned":1,
            "top":0,"any":1,"rows":[{"seed":42,"countA":2,"countB":2,"leader":4.0,"minimum":0.1,
            "leaderA":"1.1","leaderB":"1.1","poseA":"1.2","poseB":"1.2"}]});
        let mut draw = |ui: &mut Ui| pair(ui, &state, &comparison, &mut job);
        panel.click("Starts 1700 and 1701   ·   1 of 1 seeds paired", &mut draw);
        for _ in 0..16 {
            panel.show(&mut draw);
        }
        panel.label("Rank one · 1700 · 1.1 · alpha");
        panel.click("Closest · 1701 · 1.2 · beta", &mut draw);
        assert_eq!(
            job,
            json!({"op":"pose","state":"test","id":"beta","pose":"1.2"})
        );
    }
}

#[test]
fn reference_recovery_opens_exact_lower_rank() {
    let state=json!({"state":"s","archives":[{"id":"a","poses":[{"id":"2.1"},{"id":"2.2"}]}],
      "evidence":{"recovery":[{"archive":"a","reference":"ref","start":1700,"planned":1,"top":0,"lower":1,
         "misses":0,"missing":0,"rows":[{"seed":7,"run":2,"outcome":"Lower rank only","leader":"2.1",
         "best":"2.2","leaderRmsd":3.05,"bestRmsd":1.7}]}],"agreement":{"inputs":1,"groups":1,"pairs":[],
         "raw":1,"planned":1,"finished":1,"held":0}}});
    for width in [280.,415.] {
        let mut panel=crate::ui_test::Panel::new(width);
        let mut job=J::Null;
        let mut draw=|ui:&mut Ui|show(ui,&state,&mut job);
        panel.click("Start 1700 · 0 of 1 first · 1 lower only",&mut draw);
        panel.click("Nearest 2.2 · 1.700 Å",&mut draw);
        assert_eq!(job,json!({"op":"pose","state":"s","id":"a","pose":"2.2"}));
    }
}

#[test]
fn opens_the_requested_archive_and_pose() {
    for width in [310., 480., 920.] {
        let mut panel = crate::ui_test::Panel::new(width);
        let mut job = J::Null;
        let state = json!({"state":"sample","archives":[{"id":"first","poses":[{"id":"1.2"}]},
            {"id":"second","poses":[{"id":"1.2"}]}]});
        panel.click("Open source pose", |ui| {
            pose(
                ui,
                &mut job,
                &state,
                &json!("second"),
                &json!("1.2"),
                "Open source pose",
            );
        });
        assert_eq!(
            job,
            json!({"op":"pose","state":"sample","id":"second","pose":"1.2"})
        );
    }
}
