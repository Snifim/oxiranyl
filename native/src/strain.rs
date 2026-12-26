//! The review belongs to a specific archive and pose. It never writes back to the study.
use super::*;
use glam::Vec3;
#[derive(Default)]
pub struct Panel {
    pub data: J,
    selected: usize,
    point: usize,
    color: bool,
    h: bool,
    pick: bool,
}
fn angle(v: &J) -> String {
    v.as_f64()
        .map_or_else(|| "—".into(), |a| format!("{a:.1}°"))
}
fn ink(delta: f64) -> Vec3 {
    if delta < 0. {
        Vec3::new(0.06, 0.76, 0.8)
    } else {
        Vec3::new(0.48, 0.36, 0.94).lerp(Vec3::new(1., 0.14, 0.07), (delta as f32 / 3.).min(1.))
    }
}
impl Panel {
    pub fn accept(&mut self, v: J) {
        if self.data["key"] != v["key"] {
            *self = Self::default();
        }
        self.selected = v["selected"].as_u64().unwrap_or(0) as usize;
        self.data = v;
    }
    pub fn paint(&self, key: &str, m: &mut Molecule, allow: bool) {
        if self.data["key"] != key || m.xyz.len() != list(&self.data["atoms"]).len() {
            return;
        }
        if self.h {
            m.modeled = list(&self.data["hydrogens"])
                .iter()
                .map(|h| (h[0].as_u64().unwrap() as usize, vec3(&h[1])))
                .collect();
        }
        if !allow || !(self.color || self.pick) {
            return;
        }
        m.axes = vec![None; m.bonds.len()];
        for (n, r) in list(&self.data["rotors"]).iter().enumerate() {
            let path = &r["path"];
            if let Some(k) = m.bonds.iter().position(|&[i, j]| {
                (path[1] == i && path[2] == j) || (path[1] == j && path[2] == i)
            }) {
                if self.pick && n == self.selected {
                    m.axes[k] = Some(Vec3::new(1., 0.8, 0.05));
                } else if self.color {
                    m.axes[k] = r["difference"].as_f64().map(ink);
                }
            }
        }
    }
    pub fn controls(
        &mut self,
        ui: &mut Ui,
        key: &str,
        index: usize,
        jobs: &mut jobs::Jobs,
        rev: &mut u64,
    ) -> Option<J> {
        let mut request = None;
        ui.collapsing("Ligand strain and torsions",|ui|{
        small(ui,"Local MMFF94 · isolated ligand, modeled H. The pose stays fixed. No binding energy or replacement Vina score.");
        let base=serde_json::json!({"action":"study_strain","index":index,"key":key,"confirmed":true});
        if self.data["key"]!=key {
            if ui.add_enabled(!jobs.busy(),egui::Button::new("Measure ligand strain")).clicked(){request=Some(base);}
            return;
        }
        let v=&self.data;
        ui.strong(format!("Local strain   {:.2} kcal/mol",num(&v["strain"])));
        small(ui,&format!("Fixed pose {:.2}  −  relaxed {:.2}   ·   charge {:+}   ·   RDKit {}",num(&v["energy"]),num(&v["minimum"]),v["charge"].as_i64().unwrap_or(0),v["rdkit"].as_str().unwrap_or_default()));
        ui.collapsing("Source and method",|ui|{
            ui.label(v["method"].as_str().unwrap_or_default());
            ui.label(format!("Run {} · Rank {}",v["source"]["run"],v["source"]["rank"]));
            for item in ["archive","ligand"]{ui.label(format!("{item} SHA-256"));ui.monospace(v["source"][item].as_str().unwrap_or_default());}
        });
        if ui.button("Save ligand report…").clicked(){jobs.status=jobs::save("ligand-strain.json",&serde_json::to_vec_pretty(v).unwrap());}
        let before=(self.selected,self.color,self.h,self.pick);
        ui.checkbox(&mut self.h,"Show modeled hydrogens");
        let rows=list(&v["rotors"]);
        if rows.is_empty(){small(ui,"No eligible acyclic heavy-atom torsion.");if before.2!=self.h{*rev+=1;}return;}
        ui.separator();
        ui.strong("Torsion · central bond");
        egui::ComboBox::from_id_salt("torsion").width(ui.available_width().min(255.)).selected_text(rows[self.selected]["name"].as_str().unwrap()).show_ui(ui,|ui|{
            for (i,r) in rows.iter().enumerate(){ui.selectable_value(&mut self.selected,i,r["name"].as_str().unwrap());}
        });
        let r=&rows[self.selected];
        ui.label(format!("Docked {}    ·    Relaxed {}",angle(&r["docked"]),angle(&r["relaxed"])));
        ui.label(format!("Reference {}    ·    Δ {}",angle(&r["reference"]),angle(&r["delta"])));
        if let Some(d)=r["difference"].as_f64(){ui.label(format!("Δ proper torsion   {d:+.2} kcal/mol"));}
        small(ui,"Docked minus relaxed proper terms around this axis. Other forces also change. Some single bonds are restricted.");
        ui.checkbox(&mut self.pick,"Mark selected axis in gold");
        ui.checkbox(&mut self.color,"Color torsional changes");
        small(ui,"Teal < 0, violet 0, red ≥ 3 kcal/mol. Turn off bond stretch and heatmap to see axis colors.");
        if before!=(self.selected,self.color,self.h,self.pick){*rev+=1;}
        if v["selected"]==self.selected {plot(ui,r,list(&v["curve"]),&mut self.point);}
        else if ui.add_enabled(!jobs.busy(),egui::Button::new("Scan 24 angles")).clicked(){
            let mut job=base;job["scan"]=self.selected.into();request=Some(job);
        }
    });
        request
    }
}
fn plot(ui: &mut Ui, r: &J, rows: &[J], point: &mut usize) {
    if rows.len() != 24 || !rows.iter().any(|p| p["relative"].is_number()) {
        small(
            ui,
            "No complete scan with converged samples. Review the ligand report.",
        );
        return;
    }
    let high = rows
        .iter()
        .filter_map(|x| x["relative"].as_f64())
        .fold(0.01, f64::max);
    ui.label("Relative MMFF94 · kcal/mol");
    let (rect, response) = ui.allocate_exact_size(
        egui::vec2(ui.available_width().min(450.), 105.),
        egui::Sense::click_and_drag(),
    );
    let p = ui.painter_at(rect);
    let rect = rect.shrink(5.);
    let x = |a: f64| rect.left() + rect.width() * ((a + 180.) / 360.) as f32;
    let fg = ui.visuals().text_color();
    p.line_segment([rect.left_bottom(), rect.right_bottom()], (1., fg));
    let gold = egui::Color32::from_rgb(215, 144, 32);
    let blue = egui::Color32::from_rgb(23, 166, 162);
    for (a, c) in [("docked", gold), ("reference", blue)] {
        if let Some(deg) = r[a].as_f64() {
            p.vline(x(deg), rect.y_range(), (2., c));
        }
    }
    if let Some(pos) = response.interact_pointer_pos() {
        *point = (((pos.x - rect.left()) / rect.width().max(1.)) * 24.)
            .round()
            .clamp(0., 23.) as usize;
    }
    let mut prev = None;
    for (i, row) in rows.iter().enumerate() {
        let Some(y) = row["relative"].as_f64() else {
            prev = None;
            continue;
        };
        let xy = egui::pos2(
            x(num(&row["target"])),
            rect.bottom() - rect.height() * (y / high) as f32,
        );
        if let Some(b) = prev {
            p.line_segment([b, xy], (1.25, fg));
        }
        p.circle_filled(xy, if *point == i { 4.5 } else { 2. }, fg);
        prev = Some(xy);
    }
    ui.horizontal_wrapped(|ui| {
        ui.colored_label(gold, "Docked");
        if r["reference"].is_number() {
            ui.colored_label(blue, "Reference");
        }
    });
    let row = &rows[*point];
    let y = row["relative"]
        .as_f64()
        .map_or_else(|| "unresolved".to_string(), |v| format!("{v:.2} kcal/mol"));
    ui.monospace(format!("{}    {y}", angle(&row["target"])));
    small(ui,&format!("−180° to +180° · peak {high:.2} · drag to read. Gaps failed convergence or angle checks. Each point starts at the saved pose and relaxes with one angle restrained."));
}

#[test]
fn saved_imatinib_uses_checked_orders_and_only_marks_the_selected_pose() {
    let data = crate::data::Data::new();
    let r = &data.abl["results"];
    let mut m = Molecule::from(r, &r["runs"][0]["poses"][0]["xyz"]);
    assert_eq!(m.bonds.len(), 41);
    assert!(m.topology.orders.contains(&crate::chemistry::Order::Double));
    assert!(m
        .topology
        .orders
        .contains(&crate::chemistry::Order::Aromatic));
    let mut panel = Panel::default();
    panel.accept(
        serde_json::json!({"key":"1iep/0/0","atoms":r["atoms"],"rotors":[{"path":[11,12,13,14]}]}),
    );
    panel.pick = true;
    panel.paint("1iep/1/0", &mut m, true);
    assert!(m.axes.is_empty());
    panel.paint("1iep/0/0", &mut m, true);
    assert_eq!(m.axes.iter().flatten().count(), 1);
}
