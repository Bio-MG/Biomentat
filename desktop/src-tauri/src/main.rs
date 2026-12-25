// Biomentat v2.0 — Tauri v2 desktop launcher (offline-strict, loopback-only).
// License: GPL-3.0

#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::{Arc, Mutex};
use std::thread;
use std::time::{Duration, Instant};
use tauri::{Manager, RunEvent};

const LOOPBACK: &str = "127.0.0.1";
const STARTUP_TIMEOUT_SECS: u64 = 60;

struct ShinyChild(Arc<Mutex<Option<Child>>>);

impl ShinyChild {
    fn kill_if_running(&self) {
        if let Ok(mut guard) = self.0.lock() {
            if let Some(mut child) = guard.take() {
                let _ = child.kill();
                let _ = child.wait();
            }
        }
    }
}

impl Drop for ShinyChild {
    fn drop(&mut self) {
        self.kill_if_running();
    }
}

fn pick_free_loopback_port() -> u16 {
    TcpListener::bind((LOOPBACK, 0))
        .expect("Failed to bind free loopback port on 127.0.0.1")
        .local_addr()
        .expect("Failed to read bound socket address")
        .port()
}

fn resolve_rscript_binary(resource_dir: Option<&Path>) -> PathBuf {
    let exe = if cfg!(windows) {
        "Rscript.exe"
    } else {
        "Rscript"
    };

    if let Ok(r_home) = std::env::var("BIOMENTAT_R_HOME") {
        let candidate = PathBuf::from(r_home).join("bin").join(exe);
        if candidate.exists() {
            return candidate;
        }
    }

    if let Some(res_dir) = resource_dir {
        let bundled = res_dir.join("r-portable").join("bin").join(exe);
        if bundled.exists() {
            return bundled;
        }
    }

    PathBuf::from(exe)
}

fn resolve_app_dir(resource_dir: Option<&Path>) -> PathBuf {
    if let Ok(app_dir) = std::env::var("BIOMENTAT_APP_DIR") {
        let p = PathBuf::from(app_dir);
        if p.join("app.R").exists() {
            return p;
        }
    }
    if let Some(res_dir) = resource_dir {
        let bundled = res_dir.join("app");
        if bundled.join("app.R").exists() {
            return bundled;
        }
    }
    std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."))
}

fn spawn_shiny_server(rscript: &Path, app_dir: &Path, port: u16) -> std::io::Result<Child> {
    let expr = format!(
        "shiny::runApp('.', host='{}', port={}, launch.browser=FALSE)",
        LOOPBACK, port
    );
    Command::new(rscript)
        .current_dir(app_dir)
        .env("BIOMENTAT_OFFLINE_STRICT", "TRUE")
        .env("BIOMENTAT_DESKTOP", "1")
        .env("LC_ALL", "C.UTF-8")
        .arg("-e")
        .arg(expr)
        .stdout(Stdio::null())
        .stderr(Stdio::piped())
        .spawn()
}

fn wait_for_loopback(port: u16, timeout: Duration) -> bool {
    let deadline = Instant::now() + timeout;
    let addr = format!("{}:{}", LOOPBACK, port);
    while Instant::now() < deadline {
        if TcpStream::connect(&addr).is_ok() {
            return true;
        }
        thread::sleep(Duration::from_millis(250));
    }
    false
}

fn main() {
    let child_handle: Arc<Mutex<Option<Child>>> = Arc::new(Mutex::new(None));
    let cleanup_handle = Arc::clone(&child_handle);

    let app = tauri::Builder::default()
        .manage(ShinyChild(Arc::clone(&child_handle)))
        .setup(move |app| {
            let res_dir = app.path().resource_dir().ok();
            let rscript = resolve_rscript_binary(res_dir.as_deref());
            let app_dir = resolve_app_dir(res_dir.as_deref());
            let port = pick_free_loopback_port();

            let child = spawn_shiny_server(&rscript, &app_dir, port)
                .expect("Failed to spawn local Rscript Shiny server");
            if let Ok(mut guard) = child_handle.lock() {
                *guard = Some(child);
            }

            let app_handle = app.handle().clone();
            thread::spawn(move || {
                if wait_for_loopback(port, Duration::from_secs(STARTUP_TIMEOUT_SECS)) {
                    let target = format!("http://{}:{}/", LOOPBACK, port);
                    if let Some(win) = app_handle.get_webview_window("main") {
                        let js = format!("window.location.replace('{}');", target);
                        let _ = win.eval(&js);
                    }
                }
            });

            Ok(())
        })
        .build(tauri::generate_context!())
        .expect("Failed to build Biomentat Desktop Tauri application");

    app.run(move |_app_handle, event| {
        if matches!(event, RunEvent::ExitRequested { .. } | RunEvent::Exit) {
            if let Ok(mut guard) = cleanup_handle.lock() {
                if let Some(mut child) = guard.take() {
                    let _ = child.kill();
                    let _ = child.wait();
                }
            }
        }
    });
}
