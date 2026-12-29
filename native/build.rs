use std::{
    env,
    process::Command,
    time::{SystemTime, UNIX_EPOCH},
};

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git")
        .args(args)
        .current_dir("..")
        .output()
        .ok()?;
    out.status
        .success()
        .then(|| String::from_utf8_lossy(&out.stdout).trim().to_owned())
}

fn utc_date(epoch: u64) -> String {
    let mut days = epoch / 86400;
    assert!(days < 2932897, "Build date outside 1970 through 9999");
    for year in 1970..=9999 {
        let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
        for (month, length) in [
            31,
            if leap { 29 } else { 28 },
            31,
            30,
            31,
            30,
            31,
            31,
            30,
            31,
            30,
            31,
        ]
        .into_iter()
        .enumerate()
        {
            if days < length {
                return format!("{year}-{:02}-{:02}", month + 1, days + 1);
            }
            days -= length;
        }
    }
    unreachable!()
}

fn provenance(build: u32) {
    for name in ["SOURCE_DATE_EPOCH", "OXIRANYL_BUILD_METADATA"] {
        println!("cargo:rerun-if-env-changed={name}");
    }
    println!("cargo:rerun-if-changed=../docs/scientific-validation.md");
    let inputs = [
        "native/src",
        "native/Cargo.toml",
        "native/Cargo.lock",
        "native/build.rs",
        "native/macos",
        "native/data",
        "native/worker.py",
        "chemflow",
        "benchmarks",
        "examples/validation",
        "examples/assays",
        "docs",
    ];
    for name in inputs {
        let path = format!("../{name}");
        println!("cargo:rerun-if-changed={path}");
    }
    if let Some(dir) = git(&["rev-parse", "--absolute-git-dir"]) {
        for part in ["HEAD", "index", "packed-refs"] {
            if std::path::Path::new(&dir).join(part).exists() {
                println!("cargo:rerun-if-changed={dir}/{part}");
            }
        }
        if let Some(branch) = git(&["symbolic-ref", "-q", "HEAD"]) {
            println!("cargo:rerun-if-changed={dir}/{branch}");
        }
    }
    let revision = git(&["rev-parse", "--verify", "HEAD"])
        .filter(|r| r.len() == 40 && r.bytes().all(|b| b.is_ascii_hexdigit()));
    let mut args = vec!["status", "--porcelain", "--untracked-files=all", "--"];
    args.extend(inputs);
    let status = git(&args);
    let dirty = match status {
        Some(s)
            if s.lines()
                .all(|line| line.starts_with("?? ") && line.ends_with("/.DS_Store")) =>
        {
            "false"
        }
        Some(_) => "true",
        None => "null",
    };
    let hash = revision.as_deref().unwrap_or("unknown");
    let epoch = env::var("SOURCE_DATE_EPOCH")
        .map(|s| s.parse().expect("Invalid SOURCE_DATE_EPOCH"))
        .unwrap_or_else(|_| {
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .expect("Clock before epoch")
                .as_secs()
        });
    let date = utc_date(epoch);
    let version = env::var("CARGO_PKG_VERSION").unwrap();
    let record = format!(
        r#"{{"application":"{version}","build":"{build}","gitCommit":"{hash}","dirty":{dirty},"buildDateUTC":"{date}"}}"#
    );
    let path = std::path::PathBuf::from(env::var_os("OUT_DIR").unwrap()).join("build.json");
    std::fs::write(path, &record).unwrap();
    if let Some(path) = env::var_os("OXIRANYL_BUILD_METADATA") {
        std::fs::write(path, record).expect("Packaged worker build manifest");
    }
    println!("cargo:rustc-env=OXIRANYL_DATE={date}");
    println!("cargo:rustc-env=OXIRANYL_GIT={hash}");
    println!(
        "cargo:rustc-env=OXIRANYL_STATE={}",
        match dirty {
            "true" => " · modified",
            "false" => "",
            _ => " · unverified",
        }
    );
}

// Read only the saved object literal. No JavaScript interpreter or web runtime.
fn main() {
    println!("cargo:rerun-if-changed=macos/Info.plist");
    let plist = std::fs::read_to_string("macos/Info.plist").expect("Mac release manifest");
    let field = |key: &str| {
        plist
            .split_once(&format!("<key>{key}</key>"))
            .unwrap()
            .1
            .trim_start()
            .strip_prefix("<string>")
            .unwrap()
            .split_once("</string>")
            .unwrap()
            .0
    };
    assert_eq!(
        field("CFBundleShortVersionString"),
        std::env::var("CARGO_PKG_VERSION").unwrap()
    );
    let number = field("CFBundleVersion")
        .parse::<u32>()
        .expect("numeric build");
    println!("cargo:rustc-env=OXIRANYL_BUILD={number}");
    provenance(number);
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos") {
        let arch = match std::env::var("CARGO_CFG_TARGET_ARCH").unwrap().as_str() {
            "aarch64" => "arm64",
            "x86_64" => "x86_64",
            other => panic!("Unsupported Mac target {other}"),
        };
        let object =
            std::path::PathBuf::from(std::env::var_os("OUT_DIR").unwrap()).join("commands.o");
        println!("cargo:rerun-if-changed=macos/commands.m");
        let status = std::process::Command::new("xcrun")
            .args([
                "clang",
                "-target",
                &format!("{arch}-apple-macos14.0"),
                "-fobjc-arc",
                "-c",
                "macos/commands.m",
                "-o",
            ])
            .arg(&object)
            .status()
            .unwrap();
        assert!(status.success(), "Failed to compile AppKit commands");
        println!("cargo:rustc-link-arg={}", object.display());
        println!("cargo:rustc-link-lib=framework=AppKit");
        println!("cargo:rustc-link-lib=framework=CoreText");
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
