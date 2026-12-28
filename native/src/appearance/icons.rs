//! Path icons when a platform symbol isn't available. Coordinates use a 16 pt box.
use super::egui::{self, Color32, Rect, Stroke, StrokeKind, Ui};
pub fn vector(ui: &Ui, name: &str, r: Rect, color: Color32) {
    let p = ui.painter();
    let pt = |x: f32, y: f32| r.min + egui::vec2(x, y) * r.width() / 16.;
    let stroke = Stroke::new(1.25_f32, color);
    let path = |points: &[(f32, f32)]| {
        p.add(egui::Shape::line(
            points.iter().map(|&(x, y)| pt(x, y)).collect(),
            stroke,
        ));
    };
    let box_at = |a, b, c, d| {
        p.rect_stroke(
            Rect::from_min_max(pt(a, b), pt(c, d)),
            2,
            stroke,
            StrokeKind::Middle,
        );
    };
    let ring = |x, y, radius: f32| {
        p.circle_stroke(pt(x, y), radius * r.width() / 16., stroke);
    };
    match name {
        "sidebar.left" | "sidebar.right" | "rectangle.split.3x1" => {
            box_at(1., 2., 15., 14.);
            if name != "sidebar.right" {
                path(&[(5., 2.), (5., 14.)]);
            }
            if name != "sidebar.left" {
                path(&[(11., 2.), (11., 14.)]);
            }
        }
        "chevron.left" => path(&[(10.5,3.),(5.5,8.),(10.5,13.)]),
        "chevron.right" => path(&[(5.5,3.),(10.5,8.),(5.5,13.)]),
        "magnifyingglass" => {
            ring(6.5, 6.5, 5.);
            path(&[(10., 10.), (15., 15.)]);
        }
        "info.circle" => {
            ring(8., 8., 7.);
            path(&[(7., 7.), (8., 7.), (8., 12.)]);
            ring(8., 4.5, 0.5);
        }
        "cube" => {
            path(&[
                (8., 1.),
                (15., 5.),
                (15., 11.),
                (8., 15.),
                (1., 11.),
                (1., 5.),
                (8., 1.),
            ]);
            path(&[(1., 5.), (8., 9.), (15., 5.)]);
            path(&[(8., 9.), (8., 15.)]);
        }
        "point.3.connected.trianglepath.dotted" => {
            path(&[(5., 4.), (11., 4.)]);
            path(&[(4., 6.), (7., 11.)]);
            path(&[(12., 6.), (9., 11.)]);
            for (x, y) in [(3., 4.), (13., 4.), (8., 13.)] {
                ring(x, y, 2.);
            }
        }
        "folder" => path(&[
            (1., 13.),
            (1., 3.),
            (6., 3.),
            (8., 5.),
            (15., 5.),
            (15., 13.),
            (1., 13.),
        ]),
        "square.and.arrow.up" => {
            path(&[
                (4., 7.),
                (2., 7.),
                (2., 15.),
                (14., 15.),
                (14., 7.),
                (12., 7.),
            ]);
            path(&[(8., 10.), (8., 1.)]);
            path(&[(4., 5.), (8., 1.), (12., 5.)]);
        }
        "waveform.path.ecg" => path(&[
            (0., 8.),
            (4., 8.),
            (6., 2.),
            (9., 14.),
            (11., 6.),
            (12., 8.),
            (16., 8.),
        ]),
        "chart.bar" => {
            for (x, y) in [(2., 9.), (7., 5.), (12., 2.)] {
                box_at(x, y, x + 2., 14.);
            }
        }
        "checkmark.seal" => {
            ring(8., 8., 7.);
            path(&[(4., 8.), (7., 11.), (12., 5.)]);
        }
        "cpu" => {
            box_at(3., 3., 13., 13.);
            box_at(6., 6., 10., 10.);
            for x in [5., 8., 11.] {
                path(&[(x, 1.), (x, 3.)]);
                path(&[(x, 13.), (x, 15.)]);
            }
        }
        "brain.head.profile" => {
            ring(8., 7., 6.);
            path(&[(6., 13.), (6., 15.), (11., 15.), (11., 12.)]);
            path(&[(8., 1.), (8., 12.)]);
        }
        "books.vertical" => {
            box_at(1., 2., 4., 14.);
            box_at(6., 2., 9., 14.);
            path(&[(11., 3.), (14., 14.)]);
        }
        "book" => {
            box_at(1., 3., 15., 13.);
            path(&[(8., 3.), (8., 13.)]);
        }
        "list.bullet.rectangle" => {
            box_at(1., 2., 15., 14.);
            for y in [5., 8., 11.] {
                path(&[(5., y), (12., y)]);
            }
        }
        "scalemass" => {
            path(&[(2., 5.), (14., 5.)]);
            path(&[(8., 2.), (8., 14.)]);
            path(&[(4., 14.), (12., 14.)]);
            for x in [4., 12.] {
                path(&[(x, 5.), (x - 2.5, 10.), (x + 2.5, 10.), (x, 5.)]);
            }
        }
        "arrow.up.left.and.arrow.down.right" => {
            path(&[(2., 7.), (2., 2.), (7., 2.)]);
            path(&[(2., 2.), (14., 14.)]);
            path(&[(9., 14.), (14., 14.), (14., 9.)]);
        }
        _ => {
            ring(8., 8., 6.);
            ring(8., 8., 2.);
            path(&[(0., 8.), (4., 8.)]);
            path(&[(12., 8.), (16., 8.)]);
        }
    }
}
