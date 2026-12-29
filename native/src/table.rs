//! Sort and resize a projection. Selection always refers to the source row.
use eframe::egui::{self, Align2, FontId, Sense, Ui};

#[derive(Default, Clone)]
struct State {
    widths: Vec<f32>,
    sort: Option<(usize, bool)>,
    metrics: Option<(u64, Vec<f32>, bool)>,
}

impl State {
    fn measure(
        &mut self,
        headers: &[&str],
        rows: &[Vec<String>],
        scale: f32,
        dark: bool,
        mut width: impl FnMut(&str, bool) -> f32,
    ) {
        use std::hash::{Hash, Hasher};
        let mut signature = std::collections::hash_map::DefaultHasher::new();
        headers.hash(&mut signature);
        rows.hash(&mut signature);
        scale.to_bits().hash(&mut signature);
        dark.hash(&mut signature);
        let signature = signature.finish();
        if self.metrics.as_ref().is_none_or(|m| m.0 != signature) {
            let mut minima: Vec<_> = headers.iter().map(|h| width(h, false) + 28.).collect();
            let mut bounds = false;
            for row in rows {
                for (i, s) in row.iter().enumerate() {
                    minima[i] = minima[i].max(width(s, i != 0) + 20.);
                    bounds |= s.trim_start().starts_with(['<', '>', '≤', '≥']);
                }
            }
            self.metrics = Some((signature, minima, bounds));
        }
    }
}

fn magnitude(s: &str) -> Option<f64> {
    let token = s
        .trim()
        .trim_start_matches(['<', '>', '≤', '≥'])
        .split_whitespace()
        .next()?
        .trim_end_matches('%');
    token
        .replace('−', "-")
        .parse::<f64>()
        .ok()
        .filter(|v| v.is_finite())
}
fn order(rows: &[Vec<String>], sort: Option<(usize, bool)>) -> Vec<usize> {
    let mut indices: Vec<_> = (0..rows.len()).collect();
    if let Some((column, desc)) = sort {
        indices.sort_by(|&i, &j| {
            let a = &rows[i][column];
            let b = &rows[j][column];
            let missing = |s: &str| matches!(s, "" | "—" | "N/A");
            if missing(a) != missing(b) {
                return missing(a).cmp(&missing(b));
            }
            let cmp = match (magnitude(a), magnitude(b)) {
                (Some(x), Some(y)) => x.total_cmp(&y),
                (Some(_), None) => std::cmp::Ordering::Less,
                (None, Some(_)) => std::cmp::Ordering::Greater,
                _ => a.cmp(b),
            };
            if desc {
                cmp.reverse()
            } else {
                cmp
            }
        });
    }
    indices
}

pub fn show(
    ui: &mut Ui,
    id: &str,
    headers: &[&str],
    rows: &[Vec<String>],
    mut selected: Option<&mut usize>,
) {
    if headers.is_empty() || rows.iter().any(|row| row.len() != headers.len()) {
        ui.colored_label(
            ui.visuals().error_fg_color,
            "Incomplete table · column count mismatch",
        );
        return;
    }
    let key = ui.id().with(("table", id, headers));
    let mut state = ui.data(|d| d.get_temp::<State>(key)).unwrap_or_default();
    let normal = FontId::proportional(13.);
    let number = FontId::monospace(13.);
    let ink = crate::appearance::colors(ui);
    let width = |s: &str, font: &FontId| {
        ui.painter()
            .layout_no_wrap(s.into(), font.clone(), ink.ink)
            .size()
            .x
    };
    state.measure(
        headers,
        rows,
        ui.ctx().pixels_per_point(),
        ui.visuals().dark_mode,
        |s, numeric| width(s, if numeric { &number } else { &normal }),
    );
    let (_, minima, bounds) = state.metrics.as_ref().unwrap();
    if *bounds {
        crate::small(ui, "Sort by reported bound · inequalities retained");
    }
    let extra =
        ((ui.available_width() - minima.iter().sum::<f32>() - 4.) / headers.len() as f32).max(0.);
    let mut widths: Vec<_> = minima.iter().map(|w| w + extra).collect();
    if state.widths.len() == widths.len() {
        for (i, w) in widths.iter_mut().enumerate() {
            *w = state.widths[i].max(minima[i]);
        }
    }
    let total = widths.iter().sum::<f32>();
    let overflow = total > ui.available_width() + 1.;
    if overflow {
        if !state.widths.is_empty() && ui.button("Reset column widths").clicked() {
            state.widths.clear();
            ui.ctx().request_repaint();
        }
        // Keep qualifier, value and units readable together. A horizontally
        // clipped table may leave only a ">" in the last visible column.
        if headers.len() > 1 && rows.len() <= 200 {
            ui.push_id(key, |ui| {
                let mut col = state.sort.map_or(0, |s| s.0.min(headers.len() - 1));
                ui.horizontal_wrapped(|ui| {
                    ui.label("Sort");
                    egui::ComboBox::from_id_salt("by")
                        .selected_text(headers[col])
                        .show_ui(ui, |ui| {
                            for (i, h) in headers.iter().enumerate() {
                                if ui.selectable_value(&mut col, i, *h).clicked() {
                                    state.sort = Some((col, false));
                                }
                            }
                        });
                    let direction = match state.sort {
                        None => "Source order",
                        Some((_, true)) => "Descending",
                        _ => "Ascending",
                    };
                    if ui.button(direction).clicked() {
                        state.sort = Some((col, state.sort == Some((col, false))));
                    }
                    if state.sort.is_some() && ui.button("Reset").clicked() {
                        state.sort = None;
                    }
                });
                for i in order(rows, state.sort) {
                    let row = &rows[i];
                    if let Some(current) = selected.as_deref_mut() {
                        if ui.selectable_label(*current == i, &row[0]).clicked() {
                            *current = i;
                        }
                    } else {
                        ui.strong(&row[0]);
                    }
                    for (label, v) in headers.iter().zip(row).skip(1) {
                        ui.horizontal_wrapped(|ui| {
                            ui.weak(*label);
                            ui.monospace(v);
                        });
                    }
                    ui.separator();
                }
            });
            ui.data_mut(|d| d.insert_temp(key, state));
            return;
        }
        crate::small(ui, "Scroll sideways for more columns");
    }
    egui::ScrollArea::horizontal().id_salt((id,"columns")).auto_shrink([false,true]).show(ui,|ui|{
    ui.set_width(total);
    ui.spacing_mut().item_spacing.y=0.;
    let (header,_)=ui.allocate_exact_size(egui::vec2(total,30.),Sense::hover());
    let mut x=header.left();
    for (i,h) in headers.iter().enumerate(){
        let end=x+widths[i];
        let cell=header.with_min_x(x).with_max_x(end);
        let hit=cell.shrink2(egui::vec2(5.,0.));
        let response=ui.interact(hit,key.with(("sort",i)),Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand);
        response.widget_info(||egui::WidgetInfo::labeled(egui::WidgetType::Button,true,format!("Sort by {h}")));
        if response.hovered()||response.has_focus(){ui.painter().rect_filled(hit,4,ink.hover);}
        if response.on_hover_text("Sort ascending, descending, then restore source order. Numeric sorting uses the displayed leading value. Drag a divider to resize.").clicked(){
            state.sort=match state.sort{Some((j,false))if i==j=>Some((i,true)),Some((j,true))if i==j=>None,_=>Some((i,false))};
        }
        let (anchor,align)=if i==0{(x+10.,Align2::LEFT_CENTER)}else{(end-10.,Align2::RIGHT_CENTER)};
        ui.painter().text(egui::pos2(anchor,cell.center().y),align,h,normal.clone(),ink.secondary);
        if let Some((_,desc))=state.sort.filter(|(j,_)|*j==i){
            let center=egui::pos2(if i==0{end-11.}else{x+11.},cell.center().y);
            let dy=if desc{2.}else{-2.};
            ui.painter().add(egui::Shape::line(vec![center+egui::vec2(-3.,-dy),center+egui::vec2(0.,dy),center+egui::vec2(3.,-dy)],egui::Stroke::new(1.5_f32,ink.ink)));
        }
        let divider=cell.with_min_x(end-1.).expand2(egui::vec2(4.,0.));
        let handle=ui.interact(divider,key.with(("width",i)),Sense::click_and_drag()).on_hover_and_drag_cursor(egui::CursorIcon::ResizeHorizontal);
        ui.painter().vline(end-1.,cell.shrink(8.).y_range(),(1.,if handle.dragged()||handle.hovered(){ink.secondary}else{ink.rule}));
        if handle.dragged(){
            state.widths=widths.clone();
            let dx=handle.drag_delta().x;
            state.widths[i]=(widths[i]+dx).clamp(minima[i],minima[i]+1024.);
            ui.ctx().request_repaint();
        }
        if handle.double_clicked(){state.widths.clear();ui.ctx().request_repaint();}
        x=end;
    }
    ui.painter().hline(header.x_range(),header.bottom(),(1.,ink.rule));
    let indices=order(rows,state.sort);
    egui::ScrollArea::vertical().id_salt((id,"rows")).max_height(if selected.is_some(){210.}else{f32::INFINITY}).show(ui,|ui|{
        for (stripe,k) in indices.into_iter().enumerate(){
            let row=&rows[k];
            let active=selected.as_deref()==Some(&k);
            let sense=if selected.is_some(){Sense::click()}else{Sense::hover()};
            let (rect,response)=ui.allocate_exact_size(egui::vec2(total,30.),sense);
            if !ui.is_rect_visible(rect){continue}
            if active||response.hovered()||response.has_focus()||stripe%2==1{
                let color=if active{ink.selected}else if response.hovered()||response.has_focus(){ink.hover}else{ink.zebra};
                ui.painter().rect_filled(rect,4,color);
            }
            let description=|| headers.iter().zip(row).map(|(h,v)| format!("{h} {v}")).collect::<Vec<_>>().join(", ");
            if let Some(current)=selected.as_deref_mut(){
                response.widget_info(||egui::WidgetInfo::selected(egui::WidgetType::SelectableLabel,true,active,description()));
                if response.clicked(){*current=k;}
                response.clone().on_hover_cursor(egui::CursorIcon::PointingHand);
            } else {
                response.widget_info(||egui::WidgetInfo::labeled(egui::WidgetType::Label,true,description()));
            }
            if overflow {
                response.on_hover_ui(|ui|{
                    for (h,s) in headers.iter().zip(row){ui.label(format!("{h}   {s}"));}
                });
            }
            let mut x=rect.left();
            for (i,s) in row.iter().enumerate(){
                let (ax,align,font)=if i==0{(x+10.,Align2::LEFT_CENTER,normal.clone())}else{(x+widths[i]-10.,Align2::RIGHT_CENTER,number.clone())};
                ui.painter().text(egui::pos2(ax,rect.center().y),align,s,font,ink.ink);
                x+=widths[i];
            }
        }
    });
 });
    ui.data_mut(|d| d.insert_temp(key, state));
}
#[test]
fn numeric_order_preserves_source_and_absent_values() {
    let data = ["−0.48", "-1.23 ± 0.05", "—", ">72", "9.5%"].map(|s| vec![s.to_owned()]);
    assert_eq!(order(&data, Some((0, false))), [1, 0, 4, 3, 2]);
    assert_eq!(order(&data, Some((0, true))), [3, 4, 0, 1, 2]);
    assert_eq!(order(&data, None), [0, 1, 2, 3, 4]);
}

#[test]
fn stable_table_skips_remeasurement_and_refreshes_bounds() {
    let mut state = State::default();
    let mut rows = vec![vec!["Test".to_string(), "42".to_string()]; 200];
    let mut calls = 0;
    let mut measure = |_: &str, _: bool| {
        calls += 1;
        12.
    };
    let headers = ["Name", "IC50"];
    state.measure(&headers, &rows, 1., true, &mut measure);
    assert!(!state.metrics.as_ref().unwrap().2);
    for _ in 0..100 {
        state.measure(&headers, &rows, 1., true, |_, _| panic!("Redundant layout"));
    }
    rows[4][1] = ">42".into();
    state.measure(&headers, &rows, 1., true, &mut measure);
    assert!(state.metrics.as_ref().unwrap().2);
    state.measure(&headers, &rows, 2., true, &mut measure);
    state.measure(&headers, &rows, 2., false, &mut measure);
    assert_eq!(calls, 4 * (2 + 2 * 200));
}
