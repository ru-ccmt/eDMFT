"""Run DFT steps and record failures at the command-line boundary."""
from collections import deque
from contextlib import ExitStack
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import time


def log_timestamp():
    """Match the local date used by the WIEN2k x launcher."""
    return time.strftime('%a %b %e %H:%M:%S %Z %Y')


def log_launch(launcher, arguments):
    with open(':log', 'a') as stream:
        print(f'{log_timestamp()}> ({launcher}) {shlex.join(arguments)}', file=stream)


def _revision(path):
    try:
        st = path.stat()
    except FileNotFoundError:
        return None
    return st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns


def _tail(stream):
    """Read only the end of a potentially large native diagnostic."""
    stream.seek(0, os.SEEK_END)
    stream.seek(max(0, stream.tell() - 2048))
    return stream.read().decode(errors='replace').strip()


def run_command(argv, *, legacy_error=None, parent_reports=False):
    """Stream stderr live. Keep a short diagnostic for the case logs on failure."""
    native_x = Path(argv[0]).name in ('x', 'x_lapw')
    if native_x and len(argv) > 1 and argv[1] in ('lapw0','lapw1','lapwso','lapw2','lcore','mixer'):
        if not any(flag in argv for flag in ('-d', '-h', '-H')):
            spin = 'up' if '-up' in argv else 'dn' if '-dn' in argv else ''
            suffix = 's' if '-sc' in argv else ''
            legacy_error = spin + argv[1] + suffix + '.error'
    flag = Path(legacy_error) if legacy_error else None
    before = _revision(flag) if flag else None
    # When run_dft launches x_dmft, the driver owns both log files. The child
    # still reports its diagnosis on stderr, even if it cannot start a worker.
    env = dict(os.environ, EDMFT_DFT_LOG_PARENT=str(os.getpid())) if parent_reports else None
    tail = deque(maxlen=6)
    with ExitStack() as stack:
        capture = None
        if native_x and not sys.stdout.isatty():
            # WIEN2k x probes /dev/stdout and needs a seekable file in batch.
            capture = stack.enter_context(tempfile.TemporaryFile(buffering=0))
        with subprocess.Popen(argv, env=env, stdout=capture, stderr=subprocess.PIPE,
                              text=True, errors='replace') as process:
            with process.stderr:
                for line in process.stderr:
                    sys.stderr.write(line)
                    sys.stderr.flush()
                    if line.strip():
                        tail.append(line.strip()[-1024:])
            status = process.wait()
        detail = [tail[-1]] if parent_reports and tail else list(tail)
        if capture:
            if status:
                detail.append(_tail(capture))
            capture.seek(0)
            with os.fdopen(os.dup(capture.fileno()), encoding='utf-8', errors='replace') as output:
                shutil.copyfileobj(output, sys.stdout)
                sys.stdout.flush()

    # Some legacy Fortran STOP paths return success but leave a message.
    # Inspect only a flag written by this invocation. Internal workers use
    # process status and exceptions and have no such file protocol.
    if flag:
        after = _revision(flag)
        if after and after != before and after[1]:
            with flag.open('rb') as stream:
                diagnostic = f'{flag}: {_tail(stream)}'
            if status == 0:
                raise RuntimeError(f'{shlex.join(map(str, argv))} returned 0 but reported {diagnostic}')
            detail.append(diagnostic)
    if status:
        raise subprocess.CalledProcessError(status, argv, stderr=' | '.join(filter(None, detail)))


def failure_case(flags=()):
    """Identify the case for an early failure, including before inputs open."""
    case = None
    for i, word in enumerate(flags):
        if word in ('-f', '--case') and i+1 < len(flags):
            case = flags[i+1]
        elif word.startswith('--case='):
            case = word.partition('=')[2]
    if case:
        return case
    name = Path.cwd().name
    if Path(name+'.struct').is_file():
        return name
    files = list(Path('.').glob('*.struct'))
    return files[0].stem if len(files) == 1 else None


def report_failure(step, case, error):
    """Return the shell status after reporting the same error to both logs."""
    code = 1
    if isinstance(error, subprocess.CalledProcessError):
        rc = error.returncode
        code = rc if rc > 0 else 128 - rc
        cmd = error.cmd if isinstance(error.cmd, str) else shlex.join(map(str, error.cmd))
        why = f'{cmd} (exit {rc})' if rc >= 0 else f'{cmd} (signal {-rc})'
        if error.stderr:
            why += ' — ' + ' '.join(error.stderr.split())[-2048:]
    elif isinstance(error, KeyboardInterrupt):
        code, why = 130, 'interrupted by user'
    elif isinstance(error, SystemExit):
        if error.code in (None, 0):
            return 0
        code = error.code if isinstance(error.code, int) else 1
        why = f'exit {code}' if isinstance(error.code, int) else str(error.code)
    else:
        why = str(error) or type(error).__name__

    message = f'{step} — {" ".join(why.splitlines())}'
    if os.environ.get('EDMFT_DFT_LOG_PARENT') == str(os.getppid()):
        print(message, file=sys.stderr, flush=True)
        return code
    line = f'{log_timestamp()}> ERROR {message}'
    print(line, file=sys.stderr, flush=True)
    logs = [Path(':log')]
    if case:
        logs.append(Path(case + '.dayfile'))
    for path in logs:
        try:
            with path.open('a') as stream:
                print(line, file=stream)
        except OSError as log_error:
            print(f'Cannot append to {path}: {log_error}', file=sys.stderr)
    return code
