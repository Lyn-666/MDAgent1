"""The tests run the way the program runs: in Python's UTF-8 mode.

The program writes Chinese text and signs such as "\u00d7" to its logs, messages and reports. Outside UTF-8 mode
Python takes the encoding of a text file from the locale of the calling thread, and the CUDA compiler of the NVIDIA
driver leaves that thread in the "C" locale (ASCII) whenever it compiles a kernel it has not compiled before. The
command line starts once more in UTF-8 mode for this reason (cli.main). The tests call the program inside the
pytest process, so without the same step the first test run on a computer, when every kernel is still new, failed
in every later test that reads or writes such text (seen 2026-12-22: 23 failures in a new environment with CUDA
11.8, none in the second run). So pytest starts once more in UTF-8 mode, too.
"""
import os
import sys


def pytest_configure(config):
    if sys.flags.utf8_mode or os.environ.get("MDAGENT_TESTS_KEEP_ENCODING"):
        return
    capture = config.pluginmanager.getplugin("capturemanager")
    if capture is not None:
        capture.stop_global_capturing()   # give the real output streams back before this process is replaced
    os.environ["PYTHONUTF8"] = "1"        # programs that the tests start inherit it
    again = [sys.executable, "-X", "utf8", "-m", "pytest", *config.invocation_params.args]
    sys.stdout.flush()
    sys.stderr.flush()
    if os.name == "nt":
        import subprocess
        os._exit(subprocess.call(again))
    os.execv(sys.executable, again)
