//! Ordered samples only. No curve fitting, downsampling or inferred values.
use crate::{
    appearance,
    egui::{self, pos2, vec2, Align2, Color32, FontId, Shape, Stroke, Ui},
};
#[derive(Clone, Copy)]
pub struct Ink {
    pub primary: Color32,
    pub second: Color32,
    pub threshold: Color32,
}
pub fn series_color(i: usize, dark: bool) -> Color32 {
    let [r, g, b] = if dark {
        [
            [214, 214, 219],
            [143, 170, 220],
            [224, 179, 122],
            [210, 165, 225],
            [233, 159, 172],
        ]
    } else {
        [
            [52, 52, 56],
            [56, 95, 148],
            [140, 77, 18],
            [109, 69, 141],
            [143, 55, 77],
        ]
    }[i % 5];
    Color32::from_rgb(r, g, b)
}
pub fn ink(ui: &Ui) -> Ink {
    let color = |i| series_color(i, ui.visuals().dark_mode);
    Ink {
        primary: color(0),
        second: color(1),
        threshold: color(2),
    }
}
fn nearest(x: f32, n: usize) -> usize {
    (x.clamp(0., 1.) * n.saturating_sub(1) as f32).round() as usize
}
fn axis(v: f64, span: f64) -> String {
    if v.abs() >= 100000. || (v != 0. && v.abs() < 0.001) {
        format!("{v:.2e}")
    } else if span > 100. {
        format!("{v:.0}")
    } else if span >= 1. {
        format!("{v:.2}")
    } else {
        format!("{v:.3}")
    }
}
// Split a signed angular trace wherever drawing a line would cross the branch cut.
fn degree_segments(values: &[f64]) -> impl Iterator<Item = std::ops::Range<usize>> + '_ {
    let cuts = values
        .windows(2)
        .enumerate()
        .filter_map(|(i, pair)| ((pair[1] - pair[0]).abs() > 180.).then_some(i + 1));
    cuts.chain(std::iter::once(values.len()))
        .scan(0, |start, end| {
            let segment = *start..end;
            *start = end;
            Some(segment)
        })
}
#[test]
fn signed_degrees_keep_wrap_boundaries_disconnected() {
    let v = [178., 179., -179., 179., 170.];
    assert_eq!(
        degree_segments(&v).collect::<Vec<_>>(),
        vec![0..2, 2..3, 3..5]
    );
}
pub struct Trace<'a> {
    pub label: &'a str,
    pub x: &'a str,
    pub labels: Option<&'a [String]>,
    pub times: Option<&'a [f64]>,
    pub a: &'a [f64],
    pub b: Option<&'a [f64]>,
    pub target: Option<f64>,
    pub focus: Option<usize>,
    pub dots: bool,
    pub wrapped_degrees: bool,
    pub interactive: bool,
    pub height: f32,
}
impl<'a> Trace<'a> {
    pub fn new(label: &'a str, a: &'a [f64]) -> Self {
        Self {
            label,
            x: "Sample",
            labels: None,
            times: None,
            a,
            b: None,
            target: None,
            focus: None,
            dots: false,
            wrapped_degrees: false,
            interactive: false,
            height: 96.,
        }
    }
    fn caption(&self, i: usize, detail: bool) -> String {
        if let Some(s) = self.labels.and_then(|l| l.get(i)) {
            return s.clone();
        }
        if let Some(t) = self.times.and_then(|l| l.get(i)) {
            return if detail {
                format!("{t:.3} ps  ·  sample {}", i + 1)
            } else {
                format!("{t:.3} ps")
            };
        }
        if i == 0 || detail {
            format!("{} {}", self.x, i + 1)
        } else {
            (i + 1).to_string()
        }
    }
    pub fn show(&self, ui: &mut Ui) -> Option<usize> {
        let n = self.a.len();
        let b = self.b.unwrap_or_default();
        if n == 0 || self.b.is_some() && b.len() != n {
            return None;
        }
        let colors = ink(ui);
        let p = appearance::colors(ui);
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for &v in self.a.iter().chain(b).chain(self.target.iter()) {
            if !v.is_finite() {
                crate::small(ui, "Trace unavailable · missing sample");
                return None;
            }
            lo = lo.min(v);
            hi = hi.max(v);
        }
        let span = hi - lo;
        let sense = if self.interactive {
            egui::Sense::click_and_drag()
        } else {
            egui::Sense::hover()
        };
        let (outer, response) = ui.allocate_exact_size(
            vec2(ui.available_width().max(1.), self.height.max(64.)),
            sense,
        );
        if outer.width() < 92. || !ui.is_rect_visible(outer) {
            return None;
        }
        let paint = ui.painter_at(outer);
        let font = FontId::monospace(11.);
        let width = |v: f64| {
            paint
                .layout_no_wrap(axis(v, span), font.clone(), p.secondary)
                .size()
                .x
        };
        let offset = width(lo).max(width(hi)) + 8.;
        let r = egui::Rect::from_min_max(
            outer.left_top() + vec2(offset, 8.),
            outer.right_bottom() - vec2(8., 22.),
        );
        if r.width() < 12. {
            return None;
        }
        let pt = |i: usize, v: f64| {
            pos2(
                if n == 1 {
                    r.center().x
                } else {
                    r.left() + r.width() * i as f32 / (n - 1) as f32
                },
                if span == 0. {
                    r.center().y
                } else {
                    r.bottom() - r.height() * ((v - lo) / span) as f32
                },
            )
        };
        let grid = (1. / ui.ctx().pixels_per_point(), p.rule);
        for y in [r.top(), r.center().y, r.bottom()] {
            paint.hline(r.x_range(), y, grid);
        }
        for v in [lo, hi] {
            paint.text(
                pt(0, v) - vec2(8., 0.),
                Align2::RIGHT_CENTER,
                axis(v, span),
                font.clone(),
                p.secondary,
            );
            if span == 0. {
                break;
            }
        }
        // Endpoints are aligned inward, interior captions are centered on the
        // actual sample. Fit those intervals, including uneven rank widths.
        let mut ticks = Vec::with_capacity(7);
        for indices in [
            if n <= 7 { (0..n).collect::<Vec<_>>() } else { vec![] },
            if n > 3 { vec![0, (n - 1) / 2, n - 1] } else { vec![] },
            if n > 1 { vec![0, n - 1] } else { vec![] },
            vec![0],
        ] {
            if indices.is_empty() { continue; }
            ticks.clear();
            let mut min_x = r.left() - 0.5;
            for i in &indices {
                let x = pt(*i, lo).x;
                let galley = paint.layout_no_wrap(self.caption(*i, false), font.clone(), p.secondary);
                let w = galley.size().x;
                let left = if n == 1 { x - w * 0.5 } else if *i == 0 { x }
                    else if *i == n - 1 { x - w } else { x - w * 0.5 };
                if left < min_x || left + w > r.right() + 0.5 { break; }
                ticks.push((x, left, galley));
                min_x = left + w + 9.;
            }
            if ticks.len() == indices.len() { break; }
        }
        for (x, left, galley) in ticks {
            paint.vline(x, r.y_range(), grid);
            paint.galley(pos2(left, r.bottom() + 6.), galley, p.secondary);
        }
        if let Some(t) = self.target {
            let y = pt(0, t).y;
            paint.extend(Shape::dashed_line(
                &[pos2(r.left(), y), pos2(r.right(), y)],
                Stroke::new(1.25_f32, colors.threshold),
                5.,
                4.,
            ));
        }
        for (values, second) in [(self.a, false), (b, true)] {
            if values.is_empty() {
                continue;
            }
            let color = if second {
                colors.second
            } else {
                colors.primary
            };
            let points = values
                .iter()
                .enumerate()
                .map(|(i, &v)| pt(i, v))
                .collect::<Vec<_>>();
            if self.dots || n == 1 {
                for q in points {
                    if second {
                        paint.rect_filled(egui::Rect::from_center_size(q, vec2(5., 5.)), 0, color);
                    } else {
                        paint.circle_filled(q, 3.5, color);
                    }
                }
            } else if self.wrapped_degrees {
                let style = Stroke::new(1.6_f32, color);
                for range in degree_segments(values) {
                    let line = &points[range];
                    if line.len() == 1 {
                        paint.circle_filled(line[0], 1.8, color);
                    } else if second {
                        paint.extend(Shape::dashed_line(line, style, 6., 3.));
                    } else {
                        paint.add(Shape::line(line.to_vec(), style));
                    }
                }
            } else if second {
                paint.extend(Shape::dashed_line(
                    &points,
                    Stroke::new(1.6_f32, color),
                    6.,
                    3.,
                ));
            } else {
                paint.add(Shape::line(points, Stroke::new(1.6_f32, color)));
            }
        }
        if let Some(i) = self.focus.filter(|&i| i < n) {
            let pos = pt(i, self.a[i]);
            paint.vline(pos.x, r.y_range(), (1., p.accent));
            paint.circle(pos, 3.5, p.accent, (1., p.viewport));
            if let Some(&v) = b.get(i) {
                paint.rect_filled(
                    egui::Rect::from_center_size(pt(i, v), vec2(6., 6.)),
                    0,
                    colors.second,
                );
            }
        }
        let pick = |x: f32| nearest((x - r.left()) / r.width(), n);
        let clicked = if self.interactive && (response.clicked() || response.dragged()) {
            response.interact_pointer_pos().map(|q| pick(q.x))
        } else {
            None
        };
        if let Some(q) = response.hover_pos().filter(|q| r.contains(*q)) {
            let i = pick(q.x);
            let hit = pt(i, self.a[i]);
            paint.vline(hit.x, r.y_range(), (1., p.secondary));
            paint.hline(r.x_range(), hit.y, (1., p.secondary));
            paint.circle_filled(hit, 3., p.accent);
            let values = if b.is_empty() {
                format!("{:.4}", self.a[i])
            } else {
                format!("A {:.4}   ·   B {:.4}", self.a[i], b[i])
            };
            response.on_hover_text(format!(
                "{}    {}\n{}",
                self.caption(i, true),
                self.label,
                values
            ));
        }
        clicked
    }
}
#[test]
fn picks_real_samples_without_fitting() {
    assert_eq!(nearest(0.47, 6), 2);
    assert_eq!(nearest(1.1, 6), 5);
    assert_eq!(nearest(-1., 6), 0);
    assert_eq!(nearest(0.55, 1), 0);
}

#[test]
fn captions_distinguish_snapshots_from_ranked_poses() {
    let mut t = Trace::new("RMSD", &[2., 1.]);
    t.times = Some(&[0., 1.32]);
    assert_eq!(t.caption(1, true), "1.320 ps  ·  sample 2");
    let labels = vec!["Run 3 · Pose 2".into(), "Run 1 · Pose 5".into()];
    t.labels = Some(&labels);
    assert_eq!(t.caption(1, false), "Run 1 · Pose 5");
}

#[test]
fn ranked_axis_labels_fit_even_for_four_poses_in_a_compact_window() {
    let values = [1., 2., 3., 4.];
    let labels: Vec<_> = (1..=4).map(|i| format!("Run 13 · Pose {i}")).collect();
    let mut trace = Trace::new("Vina", &values);
    trace.labels = Some(&labels);
    for scale in [1., 1.3, 2.] {
        for width in [310., 480., 540., 700., 850.] {
            let mut panel = crate::ui_test::Panel::new(width);
            panel.scale(scale);
            panel.show(|ui| { trace.show(ui); });
            let shown: Vec<_> = panel.labels.iter().filter(|(s, _, _)| s.starts_with("Run ")).collect();
            assert!(shown.len() >= 2, "missing labels at {width}");
            assert_eq!(shown.first().unwrap().0, labels[0]);
            assert_eq!(shown.last().unwrap().0, labels[3]);
            for (_, rect, clip) in &shown {
                assert!(clip.expand(1.).contains_rect(*rect));
            }
            for pair in shown.windows(2) {
                assert!(pair[0].1.right() + 5. <= pair[1].1.left(), "labels crowded at {width} scale {scale}, {shown:?}");
            }
        }
    }
}
