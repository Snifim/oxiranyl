//! One panel per desktop event loop. Do not enter AppKit's blocking runModal
//! from a winit redraw callback. Native sheets finish on a later frame.
use crate::{egui, App};
use std::{
    cell::RefCell,
    future::Future,
    path::PathBuf,
    pin::Pin,
    task::{Context, Poll, Waker},
    time::Duration,
};

type Selection = Option<PathBuf>;
type Task = Pin<Box<dyn Future<Output = Option<rfd::FileHandle>>>>;
type Finish = Box<dyn FnOnce(&mut App, PathBuf)>;

enum Request {
    Open(&'static [&'static str]),
    Save(String),
    #[cfg(target_os = "macos")]
    Folder,
}

struct Panel {
    request: Request,
    task: Option<Task>,
    finish: Finish,
}

thread_local! {
    static PANEL: RefCell<Option<Panel>> = const { RefCell::new(None) };
}

pub fn pending() -> bool {
    PANEL.with_borrow(Option::is_some)
}

fn enqueue(request: Request, finish: impl FnOnce(&mut App, PathBuf) + 'static) -> bool {
    PANEL.with_borrow_mut(|slot| {
        if slot.is_some() {
            return false;
        }
        *slot = Some(Panel {
            request,
            task: None,
            finish: Box::new(finish),
        });
        true
    })
}

/// Keep the selected path local to the bounded reader. Cancellation skips the callback.
pub(crate) fn pick_assay() {
    enqueue(Request::Open(&["csv"]), |app, path| {
        app.dashboard.evidence.import_assay(crate::research_data::read_assay(&path));
    });
}

pub fn pick(
    ext: &'static [&'static str],
    limit: u64,
    finish: impl FnOnce(&mut App, Result<(String, String), String>) + 'static,
) {
    enqueue(Request::Open(ext), move |app, path| {
        let data = if path
            .extension()
            .and_then(|s| s.to_str())
            .is_some_and(|suffix| {
                ext.iter()
                    .any(|allowed| suffix.eq_ignore_ascii_case(allowed))
            }) {
            crate::jobs::read_text_file(&path, limit)
        } else {
            Err(format!(
                "Choose a file with one of these extensions: {}.",
                ext.join(", ")
            ))
        };
        finish(app, data);
    });
}

#[cfg(target_os = "macos")]
pub fn folder(finish: impl FnOnce(&mut App, PathBuf) + 'static) {
    enqueue(Request::Folder, finish);
}

pub fn save(name: &str, bytes: &[u8]) -> String {
    save_owned(name, bytes.to_owned())
}
pub fn save_owned(name: &str, bytes: Vec<u8>) -> String {
    if enqueue(Request::Save(name.into()), move |app, path| {
        app.jobs.status = match crate::recovery::atomic(&path, &bytes) {
            Ok(()) => "Saved".into(),
            Err(_) => "Could not write file".into(),
        };
    }) {
        String::new()
    } else {
        "Finish the open file dialog first.".into()
    }
}

impl Panel {
    fn poll(&mut self, frame: &eframe::Frame, checking: bool) -> Poll<Selection> {
        let task = self.task.get_or_insert_with(|| {
            // Give rfd the actual renderer window. Without a parent the Mac
            // backend can fall back to the synchronous panel implementation.
            let dialog = rfd::AsyncFileDialog::new().set_parent(frame);
            let dialog = if checking {
                dialog.set_directory(std::env::current_dir().expect("test directory"))
            } else {
                dialog
            };
            match &self.request {
                Request::Open(ext) => {
                    Box::pin(dialog.add_filter("Supported files", ext).pick_file())
                }
                Request::Save(name) => Box::pin(dialog.set_file_name(name).save_file()),
                #[cfg(target_os = "macos")]
                Request::Folder => Box::pin(dialog.pick_folder()),
            }
        });
        task.as_mut()
            .poll(&mut Context::from_waker(Waker::noop()))
            .map(|file| file.map(|f| f.path().to_owned()))
    }
}

// --check-085 opens and cancels real sheets. Exercise the success path
// separately by resolving the pending request with its own test fixture.
#[cfg(target_os = "macos")]
pub(super) fn simulate_practice_selection() {
    PANEL.with_borrow_mut(|slot| {
        let panel = slot.as_mut().expect("no pending test request");
        assert!(matches!(panel.request, Request::Open(_)) && panel.task.is_none());
        let path = std::env::current_dir().unwrap().join("practice.json");
        panel.task = Some(Box::pin(std::future::ready(Some(path.into()))));
    });
}

pub fn pump(app: &mut App, ctx: &egui::Context, frame: &eframe::Frame) {
    let Some(mut panel) = PANEL.take() else {
        return;
    };
    #[cfg(target_os = "macos")]
    let checking = app.capture.as_ref().is_some_and(|s| s.files);
    #[cfg(not(target_os = "macos"))]
    let checking = false;
    match panel.poll(frame, checking) {
        Poll::Pending => {
            PANEL.set(Some(panel));
            ctx.request_repaint_after(Duration::from_millis(60));
        }
        Poll::Ready(choice) => {
            if let Some(path) = choice {
                // Keep the automated check scoped to its own synthetic file.
                if checking
                    && !(matches!(panel.request, Request::Open(_))
                        && path == std::env::current_dir().unwrap().join("practice.json"))
                {
                    eprintln!("Unexpected selection during file panel check");
                    std::process::exit(1);
                }
                (panel.finish)(app, path);
            }
            ctx.request_repaint();
        }
    }
}

#[test]
fn only_one_panel_can_own_the_next_choice() {
    assert!(!pending());
    pick(&["json"], 100, |_, _| panic!("cancel ran a callback"));
    assert!(pending());
    assert!(!save("other.json", b"x").is_empty());
    assert!(matches!(PANEL.take().unwrap().request, Request::Open(_)));
    assert!(!pending());
}
