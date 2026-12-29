// Opt-in audit driver appended to pocket_review.rs in an isolated source copy only.
#[cfg(test)]
#[test]
#[ignore]
fn coverage_0111() {
    use std::{fs, path::Path};
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../models");
    let mut output = serde_json::Map::new();
    for id in [
        "1IEP", "3ERT", "3PTB", "3TCT", "1FKJ", "1RBP", "2PRG", "1YET", "2W26", "1DRF", "3MXF",
        "1X70",
    ] {
        let data = fs::read(root.join(format!("{id}.json"))).unwrap();
        let model: J = serde_json::from_slice(&data).unwrap();
        if model.is_null() {
            continue;
        }
        let result = suggest(&model).expect("Invalid imported model");
        output.insert(
            id.into(),
            json!({"eligible":result.eligible,
            "suggested":result.sites.iter().map(|s|json!({"index":s.index,"size":s.size,
                "nearby":s.count,"chains":s.chains})).collect::<Vec<_>>() }),
        );
    }
    fs::write(
        root.join("sites.json"),
        serde_json::to_vec(&output).unwrap(),
    )
    .unwrap();
}
