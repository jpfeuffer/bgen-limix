"""Helpers for testing GIL release around native calls."""

import sys
import threading
import time


def assert_gil_released(call, worker_delay=0):
    # A worker must execute while the native call runs, not just around its edges.
    started = threading.Event()
    requested = threading.Event()
    counter = [0]

    def worker():
        started.set()
        requested.wait()
        if worker_delay:
            time.sleep(worker_delay)
        counter[0] += 1

    old_interval = sys.getswitchinterval()
    thread = threading.Thread(target=worker)
    thread.start()
    started.wait()
    try:
        deadline = time.monotonic() + 5
        # No interpreter thread switch between requesting work and entering C.
        sys.setswitchinterval(100)
        requested.set()
        while not counter[0] and time.monotonic() < deadline:
            call()
        assert counter[0] == 1
    finally:
        sys.setswitchinterval(old_interval)
        thread.join()
