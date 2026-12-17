// Read only the saved object literal. No JavaScript interpreter or web runtime.
fn main() {
    println!("cargo:rerun-if-changed=macos/Info.plist");
    let plist = std::fs::read_to_string("macos/Info.plist").expect("Mac release manifest");
    let field = |key: &str| {
        plist.split_once(&format!("<key>{key}</key>")).unwrap().1.trim_start()
            .strip_prefix("<string>").unwrap().split_once("</string>").unwrap().0
    };
    assert_eq!(field("CFBundleShortVersionString"), std::env::var("CARGO_PKG_VERSION").unwrap());
    let number = field("CFBundleVersion").parse::<u32>().expect("numeric build");
    println!("cargo:rustc-env=OXIRANYL_BUILD={number}");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        let arch = match std::env::var("CARGO_CFG_TARGET_ARCH").unwrap().as_str() {
            "aarch64" => "arm64",
            "x86_64" => "x86_64",
            other => panic!("Unsupported Mac target {other}"),
        };
        let object = std::path::PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("commands.o");
        println!("cargo:rerun-if-changed=macos/commands.m");
        let status = std::process::Command::new("xcrun")
            .args(["clang", "-target", &format!("{arch}-apple-macos14.0"),
                   "-fobjc-arc", "-c", "macos/commands.m", "-o"])
            .arg(&object).status().unwrap();
        assert!(status.success(), "Failed to compile AppKit commands");
        println!("cargo:rustc-link-arg={}", object.display());
        println!("cargo:rustc-link-lib=framework=AppKit");
    }
    let source = "../chemflow/web/research.js";
    println!("cargo:rerun-if-changed={source}");
    let js = std::fs::read_to_string(source).unwrap();
    let block = js.split_once("export const carfilzomib={").unwrap().1;
    let mut data = "{".to_string();
    for line in block.lines() {
        if line.trim() == "};" {
            break;
        }
        if let Some((key, rest)) = line
            .trim()
            .split_once(':')
            .filter(|(k, _)| k.chars().all(|c| c.is_ascii_alphanumeric()))
        {
            data += &format!("{key:?}:{rest}");
        } else {
            data += line
        }
    }
    data.push('}');
    std::fs::write(
        std::path::PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("cfz.json"),
        data,
    )
    .unwrap();
}
