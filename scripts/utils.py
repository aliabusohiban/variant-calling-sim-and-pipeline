"""Small helpers shared by the scripts."""
import logging
import os
import shutil
import subprocess
import sys


def syscall(command, allow_fail=False):
    """Run a shell command (pipes allowed). Stop with a clear error if it fails.

    'set -o pipefail' makes a pipe fail if ANY command in it fails, not just
    the last one, so an error can never produce an empty file silently.
    """
    logging.info("Run command: %s", command)
    result = subprocess.run("set -o pipefail; " + command, shell=True,
                            executable="/bin/bash", capture_output=True, text=True)
    if not allow_fail and result.returncode != 0:
        print("Error running this command:", command, file=sys.stderr)
        print("Return code:", result.returncode, file=sys.stderr)
        print("stderr:\n" + result.stderr, file=sys.stderr)
        raise Exception("Error in system call. Cannot continue")
    return result


def check_programs(names):
    """Stop early if a required program is not installed."""
    missing = [n for n in names if shutil.which(n) is None]
    if missing:
        raise Exception("These programs were not found in $PATH: %s. "
                        "Is the conda environment activated? Cannot continue" % ", ".join(missing))


def check_files(paths):
    """Stop early if an input file is missing or empty."""
    for path in paths:
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            raise Exception("Input file missing or empty: %s. Cannot continue" % path)
