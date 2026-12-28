//! Published observations stay separate from descriptors for the active record.
use super::{appearance, egui, list, small, Ui, J};
use std::collections::BTreeSet;

fn celsius(value: &J) -> String {
    value
        .as_f64()
        .filter(|v| v.is_finite() && *v > 0.)
        .map_or_else(
            || "Temperature unspecified".into(),
            |v| format!("{:.2} °C", v - 273.15),
        )
}

fn conditions(row: &J) -> String {
    let mut parts: Vec<_> = ["form", "type", "method"]
        .iter()
        .filter_map(|&key| row[key].as_str())
        .filter(|s| !s.is_empty())
        .map(|s| s.replace('_', " "))
        .collect();
    parts.push(
        row["pressure_kPa"]
            .as_f64()
            .map_or_else(|| "Pressure unspecified".into(), |p| format!("{p} kPa")),
    );
    if let Some(doi) = row["doi"].as_str().filter(|d| !d.is_empty()) {
        parts.push(format!("DOI {doi}"));
    }
    parts.join("   ·   ")
}

fn solvent(row: &J) -> &str {
    row["solvent"]
        .as_str()
        .filter(|s| !s.is_empty())
        .unwrap_or("Unspecified")
}

fn observations<'a>(rows: &'a [J], filter: &str) -> Vec<&'a J> {
    let mut subset: Vec<_> = rows
        .iter()
        .filter(|row| filter.is_empty() || solvent(row) == filter)
        .collect();
    let temp = |r: &J| r["temperature_K"].as_f64().unwrap_or(f64::INFINITY);
    subset.sort_by(|a, b| {
        temp(a)
            .total_cmp(&temp(b))
            .then_with(|| solvent(a).cmp(solvent(b)))
    });
    subset
}

pub(super) fn show(ui: &mut Ui, key: &str, lab: &J) {
    ui.add_space(8.);
    ui.heading("Reference observations");
    small(
        ui,
        "Check the sample form and conditions before comparing published values.",
    );
    for row in list(&lab["boiling"]) {
        if let Some(temp) = row["temperature_C"].as_f64() {
            ui.label(format!("Boiling point   ·   {temp} °C"));
            small(ui, &conditions(row));
        }
    }
    for row in list(&lab["thermal"]) {
        for (field, name) in [
            ("melting_K", "Melting point"),
            ("decomposition_K", "Decomposition"),
        ] {
            if row[field].is_number() {
                ui.label(format!("{name}   ·   {}", celsius(&row[field])));
                small(ui, &conditions(row));
            }
        }
    }
    let rows = list(&lab["solubility"]);
    if rows.is_empty() {
        small(ui, "No solubility observations in this reference.");
        return;
    }
    ui.push_id(("observations", key), |ui| {
        let solvents: BTreeSet<_> = rows.iter().map(solvent).collect();
        let id = ui.id().with("solvent");
        let mut filter = ui.data(|d| d.get_temp::<String>(id)).unwrap_or_default();
        if !solvents.contains(filter.as_str()) {
            filter.clear();
        }
        ui.strong("Solubility   ·   Mole fraction");
        let label = if filter.is_empty() {
            "All solvents"
        } else {
            filter.as_str()
        }
        .to_owned();
        appearance::dropdown(ui, "solvent_filter", 240., label, |ui| {
            ui.selectable_value(&mut filter, String::new(), "All solvents");
            for name in &solvents {
                ui.selectable_value(&mut filter, name.to_string(), *name);
            }
        });
        let shown = observations(rows, &filter);
        small(
            ui,
            &format!(
                "{} of {} observations   ·   {} solvents in record",
                shown.len(),
                rows.len(),
                solvents.len()
            ),
        );
        egui::ScrollArea::vertical()
            .id_salt(("solubility", &filter))
            .max_height(260.)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                for row in shown {
                    let value = row["mole_fraction"]
                        .as_f64()
                        .map_or_else(|| "Unavailable".into(), |v| v.to_string());
                    ui.label(format!(
                        "{}   ·   {}   ·   {value}",
                        solvent(row),
                        celsius(&row["temperature_K"])
                    ));
                    small(ui, &conditions(row));
                    ui.separator();
                }
            });
        ui.data_mut(|d| d.insert_temp(id, filter));
    });
}

#[test]
fn observations_keep_replicates_and_units() {
    let rows = serde_json::json!([
        {"solvent":"A","temperature_K":298.15,"pressure_kPa":99.5,"doi":"demo"},
        {"solvent":"B","temperature_K":260.15},
        {"solvent":"A","temperature_K":280.15},
        {"solvent":"A","temperature_K":298.15},
        {"solvent":"A"}
    ]);
    let all = list(&rows);
    assert_eq!(observations(all, "").len(), 5);
    let selected = observations(all, "A");
    assert_eq!(selected.len(), 4);
    assert_eq!(celsius(&selected[0]["temperature_K"]), "7.00 °C");
    assert_eq!(
        celsius(&selected[3]["temperature_K"]),
        "Temperature unspecified"
    );
    assert!(conditions(selected[1]).contains("99.5 kPa   ·   DOI demo"));
    assert!(conditions(selected[2]).contains("Pressure unspecified"));
}
