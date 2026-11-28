import os
import subprocess
import sys


def top_priority():
    """Change the scheduling priority of the process.

    Note: on POSIX this *lowers* the priority (nice 19), so tests do not
    hog the machine; on Windows it raises it to realtime.
    """

    if os.name == 'posix':
        os.nice(19)
    else:
        import win32api, win32process, win32con

        pid = win32api.GetCurrentProcessId()
        handle = win32api.OpenProcess(win32con.PROCESS_ALL_ACCESS, True, pid)
        win32process.SetPriorityClass(handle, win32process.REALTIME_PRIORITY_CLASS)


def platform_python():
    # Use the interpreter running this script (e.g. the Poetry venv)
    return sys.executable


def benchmark_everything(save_results=True, make_histogram=True, sort_by="name", min_rounds=10, workers=1):
    query = [platform_python(), "-m", "pytest", "-v",
             "--benchmark-only",
             "--benchmark-group-by=param:ord",
             "--benchmark-warmup=on",
             f"--benchmark-min-rounds={min_rounds}",
             f"--benchmark-sort={sort_by}"]
    if save_results:
        query.append("--benchmark-autosave")
    if make_histogram:
        query.append("--benchmark-histogram")

    return subprocess.call(query)


def run_tests():
    top_priority()
    return subprocess.call([platform_python(), "-m", "pytest", "-v",
                            "-m", "not benchmark and not experimental and not expensive"])


def run_benchmarks():
    top_priority()
    return benchmark_everything()


if __name__ == '__main__':
    sys.exit(run_tests())
