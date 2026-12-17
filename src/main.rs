use std::process::ExitCode;

use clap::Parser;

use orthopath::cli::Cli;
use orthopath::run_pipeline;

#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

fn main() -> ExitCode {
    let cli = Cli::parse();

    if cli.threads > 0
        && let Err(e) = rayon::ThreadPoolBuilder::new()
            .num_threads(cli.threads)
            .build_global()
    {
        eprintln!("Warning: failed to configure thread pool: {e}");
    }

    #[cfg(unix)]
    let _cursor = Cursor::hide(&cli);
    match run_pipeline(&cli) {
        Ok(_) => ExitCode::SUCCESS,
        Err(err) => {
            orthopath::ui::print_error(&err, cli.color);
            ExitCode::FAILURE
        }
    }
}

// Keep cursor and signal handling in the executable, outside the library API.
#[cfg(unix)]
struct Cursor(console::Term);

#[cfg(unix)]
impl Cursor {
    fn hide(cli: &Cli) -> Option<Self> {
        use signal_hook::{
            consts::{SIGHUP, SIGINT, SIGTERM},
            iterator::Signals,
            low_level,
        };
        if cli.quiet || !orthopath::ui::interactive() {
            return None;
        }
        let mut signals = Signals::new([SIGINT, SIGTERM, SIGHUP]).ok()?;
        std::thread::spawn(move || {
            if let Some(sig) = signals.forever().next() {
                let _ = console::Term::stderr().show_cursor();
                let _ = low_level::emulate_default_handler(sig);
            }
        });
        let term = console::Term::stderr();
        term.hide_cursor().ok()?;
        Some(Self(term))
    }
}

#[cfg(unix)]
impl Drop for Cursor {
    fn drop(&mut self) {
        let _ = self.0.show_cursor();
    }
}
