"""Subprocess execution, pipeline chaining, tool checking, and logging."""

import os
import shlex
import shutil
import subprocess as sbp
import sys
from datetime import datetime


def timestamp():
    """Return formatted current local timestamp."""
    return datetime.now().strftime('[%Y-%m-%d %H:%M:%S]')


def format_cmd(cmd):
    """Format a command argv list as a shell-escaped string for logs."""
    return ' '.join(shlex.quote(str(part)) for part in cmd)


def format_pipeline(cmds):
    """Format a sequence of command argv lists as a shell-style pipeline."""
    return ' | '.join(format_cmd(cmd) for cmd in cmds)


def check_tools(tools, context):
    """Verify required external executables exist on PATH."""
    missing = [tool for tool in tools if shutil.which(tool) is None]
    if missing:
        sys.stderr.write(
            '{} Error: Required command(s) for {} were not found on PATH: {}\n'
            '{} Please install them or activate the appropriate conda environment.\n\n'.format(
                timestamp(), context, ', '.join(missing), timestamp()
            )
        )
        sys.exit(1)


def log_command(out_dir, name, cmd_str, returncode=None, hint=None):
    """Write a failure summary log under <out_dir>/logs/."""
    log_dir = os.path.join(out_dir, 'logs')
    os.makedirs(log_dir, exist_ok=True)
    log_path = os.path.join(log_dir, '{}.log'.format(name))
    sys.stderr.write('\n{} Command failed: {}\n'.format(timestamp(), cmd_str))
    if returncode is not None:
        sys.stderr.write('{} Exit status: {}\n'.format(timestamp(), returncode))
    sys.stderr.write('{} Check "{}" for details.\n'.format(timestamp(), log_path))
    if hint:
        sys.stderr.write('{} {}\n'.format(timestamp(), hint))
    sys.stderr.write('\n')
    sys.stderr.flush()


def run_cmd(cmd, log_path, append=True, stdout_path=None):
    """Execute a command directly without a shell, capturing logs safely."""
    cmd_strs = [str(part) for part in cmd]
    mode = 'a' if append else 'w'
    os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)
    with open(log_path, mode) as log_fh:
        log_fh.write('{}\n'.format(format_cmd(cmd_strs)))
        log_fh.flush()
        if stdout_path is None:
            res = sbp.run(cmd_strs, stdout=log_fh, stderr=sbp.STDOUT)
        else:
            os.makedirs(os.path.dirname(os.path.abspath(stdout_path)), exist_ok=True)
            with open(stdout_path, 'wb') as out_fh:
                res = sbp.run(cmd_strs, stdout=out_fh, stderr=log_fh)
        if res.returncode != 0:
            raise sbp.CalledProcessError(res.returncode, cmd_strs)


def run_pipeline(cmds, log_path, append=True):
    """Run multiple commands connected via OS pipes with strict pipefail checking."""
    if not cmds:
        raise ValueError('Pipeline requires at least one command.')

    cmd_list = [[str(part) for part in cmd] for cmd in cmds]
    mode = 'a' if append else 'w'
    os.makedirs(os.path.dirname(os.path.abspath(log_path)), exist_ok=True)

    with open(log_path, mode) as log_fh:
        log_fh.write('{}\n'.format(format_pipeline(cmd_list)))
        log_fh.flush()

        procs = []
        prev_stdout = None
        try:
            for idx, cmd in enumerate(cmd_list):
                is_last = (idx == len(cmd_list) - 1)
                proc = sbp.Popen(
                    cmd,
                    stdin=prev_stdout,
                    stdout=log_fh if is_last else sbp.PIPE,
                    stderr=log_fh,
                )
                if prev_stdout is not None:
                    prev_stdout.close()
                procs.append(proc)
                prev_stdout = None if is_last else proc.stdout
        except Exception:
            if prev_stdout is not None:
                prev_stdout.close()
            for proc in procs:
                try:
                    proc.kill()
                    proc.wait()
                except OSError:
                    pass
            raise

        statuses = [proc.wait() for proc in procs]
        for status in reversed(statuses):
            if status != 0:
                raise sbp.CalledProcessError(status, format_pipeline(cmd_list))


def _query_tool_version(tool):
    exe = shutil.which(tool)
    if not exe:
        return None
    if tool == 'minibwa':
        cmd = [exe, 'version']
    elif tool == 'fastp':
        cmd = [exe, '--version']
    elif tool in ('samtools', 'bcftools', 'tabix', 'bgzip'):
        cmd = [exe, '--version']
    elif tool == 'bwa-mem2':
        cmd = [exe, 'version']
    else:
        cmd = [exe]
    try:
        res = sbp.run(cmd, capture_output=True, text=True, timeout=5, check=False)
        text = (res.stdout or '') + '\n' + (res.stderr or '')
        for line in text.splitlines():
            clean = line.strip()
            if not clean:
                continue
            if tool == 'bwa' and not clean.lower().startswith('version:'):
                continue
            return clean
    except Exception:
        pass
    return 'present'


def collect_tool_versions(tools):
    """Return mapping of external executable names to detected version strings."""
    versions = {}
    for tool in tools:
        if tool and tool not in versions:
            ver = _query_tool_version(tool)
            if ver is not None:
                versions[tool] = ver
    return versions
