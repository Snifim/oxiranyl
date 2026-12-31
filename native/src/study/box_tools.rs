//! Geometry in the original receptor frame. A preset never carries authorization.
use super::*;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) enum Source {
    Residue(usize),
    Atom(usize, usize),
    Component(usize),
}
impl Source {
    pub(super) fn from_site(site: &str, index: Option<usize>, atom: Option<usize>) -> Option<Self> {
        match (site, index, atom) {
            ("residue", Some(i), None) => Some(Self::Residue(i)),
            ("component", Some(i), None) => Some(Self::Component(i)),
            ("atom", Some(i), Some(j)) => Some(Self::Atom(i, j)),
            _ => None,
        }
    }
    fn row(self) -> Option<usize> {
        match self {
            Self::Residue(i) | Self::Atom(i, _) => Some(i),
            Self::Component(_) => None,
        }
    }
    pub(super) fn bounds(self, m: &J) -> Option<([f32; 3], f32)> {
        if let Self::Component(i) = self {
            let c = &m["components"][i];
            if c["heavy"].as_u64()? < 2 || c["name"] == "X5C" {
                return None;
            }
            let center: [f32; 3] = serde_json::from_value(c["center"].clone()).ok()?;
            let extent = c["extent"].as_f64()? as f32;
            return (extent.is_finite() && extent >= 0. && valid_center(center))
                .then_some((center, extent));
        }
        let i = self.row()?;
        let row = list(&m["rows"][i]);
        let roles = &m["receptorScope"]["selection"]["roles"];
        if roles.is_object() && roles[row.first()?.as_str()?] != "retain" {
            return None;
        }
        let n = list(row.get(2)?).len();
        if n < 2 || row.len() != 3 + 3 * n || list(&m["labels"][i]).len() != n + 1 {
            return None;
        }
        let atom = if let Self::Atom(_, j) = self { j } else { 1 };
        if atom >= n
            || m["labels"][i][atom + 1].as_str()?.trim().is_empty()
            || (matches!(self, Self::Residue(_)) && m["labels"][i][atom + 1] != "CA")
        {
            return None;
        }
        let mut center = [0.; 3];
        for (axis, x) in center.iter_mut().enumerate() {
            *x = (row[3 + 3 * atom + axis].as_f64()? * 0.001) as f32;
        }
        let mut span = 0_f32;
        if matches!(self, Self::Residue(_)) {
            for (k, x) in row[3..].iter().enumerate() {
                span = span.max(((x.as_f64()? - row[6 + k % 3].as_f64()?).abs() * 0.001) as f32);
            }
        }
        (valid_center(center) && span.is_finite()).then_some((center, span))
    }
    pub(super) fn label(self, m: &J) -> String {
        match self {
            Self::Component(i) => protocol::site_name(m, "component", Some(i)),
            Self::Residue(i) => protocol::site_name(m, "residue", Some(i)),
            Self::Atom(i, j) => format!(
                "{} · {}",
                protocol::site_name(m, "residue", Some(i)).trim_end_matches(" · Cα"),
                m["labels"][i][j + 1].as_str().unwrap_or("?")
            ),
        }
    }
}

fn valid_center(center: [f32; 3]) -> bool {
    center.iter().all(|x| x.is_finite() && x.abs() < 100000.)
}
#[derive(Clone, Copy)]
pub(super) struct BoxTools {
    // Session only. Neither a default model center nor a recovered draft is consent.
    chosen: bool,
    source: Option<Source>,
    auto: bool,
    padding: f32,
}
impl Default for BoxTools {
    fn default() -> Self {
        Self {
            chosen: false,
            source: None,
            auto: true,
            padding: 6.,
        }
    }
}
pub(super) fn fit(span: f32, padding: f32) -> Result<f32, String> {
    if !span.is_finite() || span < 0. || !(0.0..=12.).contains(&padding) {
        return Err("Invalid box dimensions.".into());
    }
    let length = ((span + padding) * 20.).ceil() / 10.;
    if length > 32. {
        return Err(format!("Need {length:.1} Å. Reduce padding, change the site or choose a manual side. Maximum 32 Å."));
    }
    Ok(length.max(8.))
}
pub(super) fn resize(side: f32, axis: egui::Vec2, delta: egui::Vec2) -> f32 {
    (side * (1. + delta.dot(axis) / axis.length_sq().max(1.))).clamp(8., 32.)
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
struct Preset {
    schema: String,
    units: String,
    model_sha256: String,
    file_sha256: String,
    model_index: u64,
    center: [f32; 3],
    side: f32,
    padding: Option<f32>,
    source: Option<Source>,
    exported_by: J,
}
impl Preset {
    fn create(j: &Jobs, t: BoxTools) -> Result<Self, String> {
        let m = &j.custom;
        let p = Self {
            schema: "oxiranyl-box/1".into(),
            units: "angstrom".into(),
            model_sha256: m["sha256"].as_str().unwrap_or("").into(),
            file_sha256: m["fileSHA256"].as_str().unwrap_or("").into(),
            model_index: m["modelIndex"].as_u64().ok_or("Missing model index.")?,
            center: j.center,
            side: j.size,
            source: t.source,
            padding: t.source.filter(|_| t.auto).map(|_| t.padding),
            exported_by: crate::provenance::record(),
        };
        p.check(m)?;
        Ok(p)
    }
    fn check(&self, m: &J) -> Result<(), String> {
        if self.schema != "oxiranyl-box/1"
            || self.units != "angstrom"
            || self.model_sha256.len() != 64
            || self.file_sha256.len() != 64
            || m["fileSHA256"] != self.file_sha256
            || m["sha256"] != self.model_sha256
            || m["modelIndex"].as_u64() != Some(self.model_index)
        {
            return Err("Choose a box saved for this exact coordinate file and model.".into());
        }
        if !(8.0..=32.).contains(&self.side)
            || self
                .center
                .iter()
                .any(|x| !x.is_finite() || x.abs() >= 100000.)
        {
            return Err("Box coordinates or side are outside supported limits.".into());
        }
        if let Some(source) = self.source {
            let (xyz, span) = source
                .bounds(m)
                .ok_or("Site unavailable. Reimport the original coordinates.")?;
            if xyz != self.center {
                return Err("The saved center disagrees with the selected site.".into());
            }
            if let Some(p) = self.padding {
                if fit(span, p)? != self.side {
                    return Err("Inconsistent padding and box side.".into());
                }
            }
        } else if self.padding.is_some() {
            return Err("Missing site for fitted box.".into());
        }
        Ok(())
    }
}
impl BoxTools {
    pub(super) fn resume(&mut self, p: &protocol::Protocol, verified: bool) {
        self.auto = false;
        self.chosen = verified;
        self.source = Source::from_site(p.site, p.anchor, p.atom);
    }
    pub(super) fn preview_side(&self, span: f32, manual: f32) -> Option<f32> {
        if self.auto {
            fit(span, self.padding).ok()
        } else {
            Some(manual)
        }
    }
    pub(super) fn ready(&self, p: &protocol::Protocol, model: &J, center: [f32; 3]) -> bool {
        !p.has_proposal() && self.applied(p, model, center)
    }
    pub(super) fn applied(&self, p: &protocol::Protocol, model: &J, center: [f32; 3]) -> bool {
        if !self.chosen || !valid_center(center) {
            return false;
        }
        match (self.source, p.site, p.anchor, p.atom) {
            (None, "model" | "manual", None, None) | (None, "cavity", Some(_), None) => true,
            (Some(s), kind, i, j) if Source::from_site(kind, i, j) == Some(s) => {
                s.bounds(model).is_some_and(|(point, _)| point == center)
            }
            _ => false,
        }
    }
}
impl App {
    pub(super) fn select_box_source(
        &mut self,
        site: &str,
        index: Option<usize>,
        atom: Option<usize>,
    ) {
        self.study.protocol.atom = atom;
        let t = &mut self.study.box_tools;
        t.chosen = true;
        t.source = Source::from_site(site, index, atom);
        if let Some(s) = t.source {
            if let Some((center, span)) = s.bounds(&self.jobs.custom) {
                self.jobs.center = center;
                if t.auto {
                    if let Ok(length) = fit(span, t.padding) {
                        self.jobs.size = length;
                    }
                }
            }
        }
    }
    pub fn resize_box(&mut self, side: f32) {
        if side.is_finite() && !self.study.protocol.has_proposal() {
            self.study.box_tools.auto = false;
            self.jobs.size = side.clamp(8., 32.);
            self.study.invalidate();
        }
    }
    fn load_box(&mut self, text: &str) -> Result<(), String> {
        if self.system != 4
            || self.study.page != 2
            || self.jobs.busy()
            || self.study.chain_preview().is_some()
            || self.study.protocol.has_proposal()
        {
            return Err("Return to the full receptor on the Box step.".into());
        }
        let p: Preset = serde_json::from_str(text).map_err(|_| "Invalid Oxiranyl box file.")?;
        p.check(&self.jobs.custom)?;
        let (kind, index) = match p.source {
            Some(Source::Residue(i)) => ("residue", Some(i)),
            Some(Source::Component(i)) => ("component", Some(i)),
            Some(Source::Atom(i, _)) => ("atom", Some(i)),
            _ => ("manual", None),
        };
        self.apply_center(kind, index, p.center);
        if let Some(Source::Atom(_, j)) = p.source {
            self.study.protocol.atom = Some(j);
        }
        self.study.box_tools = BoxTools {
            chosen: true,
            source: p.source,
            auto: p.padding.is_some(),
            padding: p.padding.unwrap_or(6.),
        };
        self.jobs.size = p.side;
        Ok(())
    }
    pub(super) fn box_controls(&mut self, ui: &mut Ui) -> bool {
        let mut valid = true;
        let t = &mut self.study.box_tools;
        let mut edited = false;
        if let Some(s) = t.source {
            edited |= ui.checkbox(&mut t.auto, "Fit side to selection").changed();
            if t.auto {
                edited |= ui
                    .add(
                        egui::Slider::new(&mut t.padding, 0.0..=12.)
                            .step_by(0.1)
                            .suffix(" Å")
                            .text("Padding"),
                    )
                    .changed();
                match s
                    .bounds(&self.jobs.custom)
                    .ok_or_else(|| {
                        "Extent unavailable. Reimport the coordinates or choose manual sizing."
                            .to_string()
                    })
                    .and_then(|(_, span)| fit(span, t.padding))
                {
                    Ok(length) => {
                        edited |= self.jobs.size != length;
                        self.jobs.size = length;
                    }
                    Err(e) => {
                        ui.colored_label(ui.visuals().error_fg_color, e);
                        valid = false;
                    }
                }
            } else if s
                .bounds(&self.jobs.custom)
                .is_some_and(|(_, span)| span > self.jobs.size * 0.5)
            {
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    "The manual box cuts through the selected group.",
                );
            }
        }
        if edited {
            self.study.invalidate();
        }
        if self.study.protocol.site == "cavity" {
            small(ui,"Save this proposal with the portable study. A box preset cannot store void provenance.");
        }

        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(
                    valid
                        && self.study.box_tools.ready(
                            &self.study.protocol,
                            &self.jobs.custom,
                            self.jobs.center,
                        )
                        && self.study.protocol.site != "cavity",
                    egui::Button::new("Save box…"),
                )
                .clicked()
            {
                match Preset::create(&self.jobs, self.study.box_tools) {
                    Ok(p) => {
                        self.jobs.status =
                            save("docking-box.json", &serde_json::to_vec_pretty(&p).unwrap())
                    }
                    Err(e) => self.study.error = e,
                }
            }
            if ui.button("Load box…").clicked() {
                pick(&["json"], 16384, |app, choice| {
                    if let Err(e) = choice.and_then(|(_, text)| app.load_box(&text)) {
                        app.study.error = e;
                    }
                });
            }
        });
        valid
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fixture() -> Jobs {
        let mut jobs = Jobs::default();
        jobs.custom = json!({"sha256":"1".repeat(64),"fileSHA256":"2".repeat(64),"modelIndex":2,
            "rows":[["B",1,["N","C","C"],1000,-1000,0,2000,-500,0,5350,1000,0]],
            "labels":[["THR","N","CA","C"]],
            "components":[{"center":[1.,2.,3.],"heavy":8,"extent":6.43}]});
        jobs
    }
    #[test]
    fn independent_anchors_padding_and_refusal() {
        let j = fixture();
        assert!(Source::Residue(0).bounds(&J::Null).is_none());
        let (xyz, span) = Source::Residue(0).bounds(&j.custom).unwrap();
        assert_eq!(xyz, [2., -0.5, 0.]);
        assert!((span - 3.35).abs() < 1e-5);
        assert_eq!(
            Source::Atom(0, 0).bounds(&j.custom),
            Some(([1., -1., 0.], 0.))
        );
        assert!(Source::Atom(0, usize::MAX).bounds(&j.custom).is_none());
        assert_eq!(
            Source::Component(0).bounds(&j.custom),
            Some(([1., 2., 3.], 6.43))
        );
        assert_eq!(fit(6.43, 6.).unwrap(), 24.9);
        assert_eq!(fit(0., 1.).unwrap(), 8.);
        assert_eq!(fit(10., 6.).unwrap(), 32.);
        assert!(fit(10.001, 6.).is_err());
        assert!(fit(f32::NAN, 0.).is_err());
    }
    #[test]
    fn center_requires_choice_and_matching_geometry_at_review() {
        let mut model = fixture().custom;
        let mut tool = BoxTools::default();
        let mut p = protocol::Protocol::default();
        let center = [2., -0.5, 0.];
        assert!(!tool.ready(&p, &model, center));
        tool.resume(&p, true);
        assert!(tool.ready(&p, &model, center));
        p.site = "atom";
        p.anchor = Some(0);
        p.atom = Some(1);
        tool.resume(&p, true);
        assert!(tool.ready(&p, &model, center));
        assert!(!tool.ready(&p, &model, [0.; 3]));
        p.propose_component(&model, 0);
        assert!(tool.applied(&p, &model, center));
        assert!(!tool.ready(&p, &model, center));
        p.clear_proposal();
        assert!(tool.ready(&p, &model, center));
        model["receptorScope"] = json!({"selection":{"roles":{"B":"exclude"}}});
        assert!(!tool.ready(&p, &model, center));
        model["receptorScope"]["selection"]["roles"]["B"] = json!("retain");
        tool.resume(&p, false);
        assert!(!tool.ready(&p, &model, center));
        p.site = "manual";
        p.anchor = None;
        p.atom = None;
        tool.resume(&p, true);
        assert!(tool.ready(&p, &model, center));
        assert!(!tool.ready(&p, &model, [f32::NAN; 3]));
    }
    #[test]
    fn preset_round_trip_is_bound_to_the_source_and_contains_no_authority() {
        let mut j = fixture();
        j.center = [1., 2., 3.];
        j.size = 24.9;
        let p = Preset::create(
            &j,
            BoxTools {
                source: Some(Source::Component(0)),
                ..Default::default()
            },
        )
        .unwrap();
        let mut doc = serde_json::to_value(&p).unwrap();
        let mut restored: Preset = serde_json::from_value(doc.clone()).unwrap();
        assert!(restored.check(&j.custom).is_ok());
        doc["confirmed"] = json!(true);
        assert!(serde_json::from_value::<Preset>(doc).is_err());
        restored.center[0] += 1.;
        assert!(restored.check(&j.custom).is_err());
        restored.center = p.center;
        restored.side = 25.;
        assert!(restored.check(&j.custom).is_err());
        for key in ["modelIndex", "sha256", "fileSHA256"] {
            let mut m = j.custom.clone();
            m[key] = J::Null;
            assert!(p.check(&m).is_err());
        }
    }
    #[test]
    fn corner_captures_drag_above_rotatable_viewer() {
        use egui::{pos2, vec2, Event, PointerButton, RawInput, Rect, Sense};
        let ctx = egui::Context::default();
        let viewport = Rect::from_min_size(pos2(0., 0.), vec2(400., 400.));
        let camera = render::Camera {
            rot: glam::Quat::IDENTITY,
            ..Default::default()
        };
        let frame = |events: Vec<Event>| {
            let mut result = None;
            let _ = ctx.run(
                RawInput {
                    screen_rect: Some(viewport),
                    events,
                    ..Default::default()
                },
                |ctx| {
                    egui::CentralPanel::default()
                        .frame(egui::Frame::NONE)
                        .show(ctx, |ui| {
                            let (rect, parent) =
                                ui.allocate_exact_size(viewport.size(), Sense::click_and_drag());
                            assert!(!parent.dragged());
                            result = paint_box(
                                ui,
                                rect,
                                &camera,
                                Vec3::ZERO,
                                20.,
                                Vec3::ZERO,
                                20.,
                                true,
                            );
                        });
                },
            );
            result
        };
        let p = pos2(300., 300.);
        frame(vec![]);
        frame(vec![Event::PointerMoved(p)]);
        frame(vec![Event::PointerButton {
            pos: p,
            button: PointerButton::Primary,
            pressed: true,
            modifiers: Default::default(),
        }]);
        assert_eq!(
            frame(vec![Event::PointerMoved(pos2(325., 325.))]),
            Some(25.)
        );
    }
    #[test]
    fn radial_drag_scales_only_the_side() {
        let axis = egui::vec2(60., 80.);
        assert_eq!(resize(20., axis, axis * 0.25), 25.);
        assert_eq!(resize(20., axis, egui::vec2(80., -60.)), 20.);
        assert_eq!(resize(20., axis, -axis), 8.);
        assert_eq!(resize(20., axis, axis), 32.);
    }
}
