use std::io;

fn main() -> std::process::ExitCode {
    zams_cli::cli_main(redirect_stdout)
}

#[cfg(any(unix, windows))]
fn redirect_stdout() -> io::Result<()> {
    unsafe extern "C" {
        #[cfg_attr(windows, link_name = "_dup2")]
        fn dup2(oldfd: i32, newfd: i32) -> i32;
    }
    // SAFETY: 2 and 1 are the standard error and output descriptors on
    // POSIX and the Windows CRT. The owned duplicate survives redirection.
    if unsafe { dup2(2, 1) } == -1 {
        return Err(io::Error::last_os_error());
    }
    Ok(())
}

#[cfg(not(any(unix, windows)))]
fn redirect_stdout() -> io::Result<()> {
    Ok(())
}
