#!/usr/bin/env python3
"""
Standalone parallel MASIC processing script for proteomics raw files.
"""
import os
import logging
import subprocess
import time
import glob
import multiprocessing
import multiprocessing as _mp
import traceback
import psutil
import signal
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial
import threading
from threading import Thread
from typing import Optional
from queue import Queue, Empty
from functools import partial


# ── Tuneable constants ────────────────────────────────────────────────────────
MAX_RETRIES = 2
RETRY_BASE_DELAY = 30
WORKER_STAGGER_DELAY = 5
LARGE_FILE_BYTE_THRESHOLD = 150_000 * 500
LARGE_FILE_MAX_WORKERS = 1
MASIC_TIMEOUT = 7_200
LARGE_FILE_GB = 1.75
MIN_FREE_RAM_GB = 4.0
MEM_POLL_INTERVAL = 10
# ─────────────────────────────────────────────────────────────────────────────

# Global lock used to stagger process launches across workers
_launch_lock = None   # initialised in worker pool context via initializer
launch_lock: multiprocessing.Lock  = None   
_mem_semaphore: multiprocessing.Semaphore = None
_stop_flag: multiprocessing.Value = None   # c_bool shared across workers

# ── Output file helpers (single source of truth) ─────────────────────────────
def _masic_output_files(base_name: str, output_dir: str) -> dict:
    """Return categorised output paths for one raw file."""
    stems = {
        "all": [
            f"{base_name}_SICs.xml",
            f"{base_name}_SICstats.txt",
            f"{base_name}_ScanStats.txt",
            f"{base_name}_ScanStatsEx.txt",
            f"{base_name}_ScanStatsConstant.txt",
            f"{base_name}_MSMS_scans.csv",
            f"{base_name}_MS_scans.csv",
        ],
        "required": [
            f"{base_name}_SICstats.txt",
            f"{base_name}_ScanStats.txt",
        ],
    }
    return {
        key: [os.path.join(output_dir, f) for f in names]
        for key, names in stems.items()
    }

def _files_ok(paths: list[str]) -> bool:
    return all(os.path.exists(p) and os.path.getsize(p) > 0 for p in paths)

# ── Memory gate ───────────────────────────────────────────────────────────────

def _wait_for_ram(needed_gb: float, poll: int = MEM_POLL_INTERVAL) -> None:
    """
    Block until the system has at least `needed_gb` of free RAM.
    Prevents multiple large-file MASIC instances from exhausting memory
    simultaneously — the #1 cause of rc=32 / silent crashes on large scans.
    """
    while True:
        free_gb = psutil.virtual_memory().available / (1024 ** 3)
        if free_gb >= needed_gb:
            return
        print(
            "RAM gate: only %.1f GB free, need %.1f GB — waiting %ds",
            free_gb, needed_gb, poll,
        )
        time.sleep(poll)

def _pool_initializer(lock, mem_sem, stop_flag):
    global _launch_lock, _mem_semaphore, _stop_flag
    _launch_lock    = lock
    _mem_semaphore  = mem_sem
    _stop_flag      = stop_flag

def _kill_tree(pid: int) -> None:
    """Kill a process and all its children (handles mono → MASIC_Console.exe tree)."""
    try:
        parent = psutil.Process(pid)
        children = parent.children(recursive=True)
        for child in children:
            try:
                child.kill()
            except psutil.NoSuchProcess:
                pass
        parent.kill()
    except psutil.NoSuchProcess:
        pass

def masic_console(msraw, datapath, masic_out, masic_exe, masic_params,
                  stagger_delay=WORKER_STAGGER_DELAY):
    """Run MASIC for one raw file. Checks module-level _stop_flag every 2s."""
    msraw_basename = os.path.basename(msraw)
    msraw_path = os.path.join(datapath, msraw_basename)

    if not os.path.isfile(msraw_path):
        print("Raw file not found: %s", msraw_path)
        return False, 32

    file_size_gb = os.path.getsize(msraw_path) / (1024 ** 3)
    is_large = file_size_gb >= LARGE_FILE_GB
    print("Starting %s (%.2f GB, large=%s)", msraw_basename, file_size_gb, is_large)

    os.makedirs(masic_out, exist_ok=True)
    progress_file = os.path.join(masic_out, f"{msraw_basename}_progress.log")

    with open(progress_file, 'w') as pf:
        pf.write(f"Started : {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        pf.write(f"File : {msraw_path}\n")
        pf.write(f"Size : {file_size_gb:.2f} GB\n")
        pf.write("=" * 60 + "\nMASIC OUTPUT:\n" + "=" * 60 + "\n")

    masic_cmd = [
        'mono', masic_exe,
        f'/I:{msraw_path}',
        f'/O:{masic_out}',
        f'/P:{masic_params}'
    ]
    if is_large:
        _wait_for_ram(MIN_FREE_RAM_GB)

    with open(progress_file, "a") as masic_log:
        if _launch_lock is not None:
            with _launch_lock:
                process = subprocess.Popen(
                    masic_cmd, stdout=masic_log, stderr=masic_log,
                )
                time.sleep(stagger_delay)
        else:
            process = subprocess.Popen(
                masic_cmd, stdout=masic_log, stderr=masic_log,
            )

        # ── Poll for stop signal every 2 s instead of a single blocking wait ──
        deadline = time.monotonic() + MASIC_TIMEOUT
        while True:
            try:
                process.wait(timeout=2.0)
                break                                   # finished normally
            except subprocess.TimeoutExpired:
                if _stop_flag is not None and _stop_flag.value:
                    print("Stop requested — killing MASIC process %s", msraw)
                    _kill_tree(process.pid)
                    return False, -2
                if time.monotonic() >= deadline:
                    _kill_tree(process.pid)
                    print("%s timed out — killed", msraw)
                    return False, -1

    rc = process.returncode
    with open(progress_file, "a") as pf:
        pf.write("=" * 60 + f"\nFinished: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
        pf.write(f"Return code: {rc}\n")

    if rc != 0:
        reason = {
            32: "File access error — locked or I/O contention",
             1: "General MASIC error — check progress log",
             2: "File not found or invalid input",
            -1: "Killed by timeout guard",
        }.get(rc, "Unknown error")
        print("%s: MASIC failed rc=%s (%s)", msraw_basename, rc, reason)
        with open(progress_file, "a") as pf:
            pf.write(f"FAILED: rc={rc} — {reason}\n")
        return False, rc

    print("Completed %s", msraw_basename)
    return True, 0

def process_masic(
    msraw: str,
    datapath: str,
    masic_out: str,
    masic_exe: str,
    masic_params: str,
    stagger_delay: int = WORKER_STAGGER_DELAY,
) -> tuple[str, bool, str | None]:
    """Worker function. Stop signal is read from module-level _stop_flag."""

    msraw_basename = os.path.basename(msraw)
    base_name  = msraw_basename.rsplit(".", 1)[0]
    outputs = _masic_output_files(base_name, masic_out)

    try:
        if _files_ok(outputs["all"]):
            print("All outputs exist for %s — skipping", msraw_basename)
            return msraw_basename, True, "Skipped - all files exist"

        if _files_ok(outputs["required"]):
            print("Required outputs exist for %s — skipping", msraw_basename)
            return msraw_basename, True, "Skipped - required files exist"

        last_rc = None
        for attempt in range(1, MAX_RETRIES + 1):
            if _stop_flag is not None and _stop_flag.value:
                return msraw_basename, False, "Stopped by user"
            if attempt > 1:
                # Exponential back-off; rc=32 is I/O contention — wait longer
                delay = RETRY_BASE_DELAY * (2 ** (attempt - 2))
                print(
                    "RETRY %s: attempt %d/%d — back-off %ds (prev rc=%s)",
                    msraw_basename, attempt, MAX_RETRIES, delay, last_rc,
                )
                time.sleep(delay)

            success, rc = masic_console(
                msraw, datapath, masic_out,
                masic_exe, masic_params,
                stagger_delay=stagger_delay,
            )
            last_rc = rc

            if _files_ok(outputs["required"]):
                if not success:
                    print(
                        "%s: rc=%s but required files OK — treating as success",
                        msraw_basename, rc,
                    )
                return msraw_basename, True, None

            if rc not in (32, -1):
                break

        missing = [
            os.path.basename(f) for f in outputs["required"]
            if not os.path.exists(f)
        ]
        return (
            msraw_basename, False,
            f"Failed after {attempt} attempt(s) rc={last_rc}; "
            f"missing: {', '.join(missing)}",
        )

    except Exception:
        print("Exception in %s:\n%s", msraw_basename, traceback.format_exc())
        return msraw_basename, False, traceback.format_exc()

def _classify_files(file_list, input_dir):
    normal, large = [], []
    for f in file_list:
        size = os.path.getsize(os.path.join(input_dir, f))
        (large if size / (1024 ** 3) >= LARGE_FILE_GB else normal).append(f)
    return normal, large

def run_masic_batch(
    input_dir,
    output_dir,
    workers = 4,
    masic_exe = "MASIC/MASIC_Console.exe",
    masic_params = "MASICParameters.xml",
    stop_event: Optional[threading.Event] = None,
) -> tuple[list[str], list[str], list[str]]:
    """
    Run MASIC on all .raw files in input_dir.
    Returns (successful_files, failed_files, skipped_files).
    """
    for label, path, check in [
        ("Input directory",  input_dir,    os.path.isdir),
        ("MASIC executable", masic_exe,    os.path.isfile),
        ("MASIC parameters", masic_params, os.path.isfile),
    ]:
        if not check(path):
            raise ValueError(f"{label} not found: {path}")

    os.makedirs(output_dir, exist_ok=True)

    # os.scandir is faster than glob for large directories
    msraw_files = [
        e.name for e in os.scandir(input_dir)
        if e.is_file() and e.name.lower().endswith(".raw")
    ]
    if not msraw_files:
        raise ValueError(f"No .raw files found in {input_dir}")

    print("=" * 60)
    print("MASIC Parallel Processing")
    print("Input : %s", input_dir)
    print("Output: %s", output_dir)
    print("Files : %d", len(msraw_files))
    print("Workers: %d", workers)
    print("=" * 60)

    # ── Pre-flight: classify files ────────────────────────────────────────────
    files_to_process, files_already_done = [], []

    for msraw in msraw_files:
        base_name = msraw.rsplit(".", 1)[0]
        outputs   = _masic_output_files(base_name, output_dir)

        if _files_ok(outputs["all"]):
            files_already_done.append(msraw)
            print("[SKIP-ALL] %s", msraw)
        elif _files_ok(outputs["required"]):
            files_already_done.append(msraw)
            print("[SKIP-REQ] %s", msraw)
        else:
            files_to_process.append(msraw)
            missing = [os.path.basename(f) for f in outputs["required"]
                       if not os.path.exists(f)]
            print("[QUEUE]    %s — missing: %s", msraw, ", ".join(missing))

    print("Already done: %d | To process: %d",
             len(files_already_done), len(files_to_process))

    if not files_to_process:
        print("Nothing to do.")
        return [], [], files_already_done

    normal_files, large_files = _classify_files(files_to_process, input_dir)

    if large_files:
        total_ram   = psutil.virtual_memory().total / (1024 ** 3)
        safe_workers = max(1, int(total_ram // (MIN_FREE_RAM_GB * 2)))
        print(
            "Large files detected (%d). System RAM: %.1f GB → max %d concurrent",
            len(large_files), total_ram, safe_workers,
        )
        for f in large_files:
            gb = os.path.getsize(os.path.join(input_dir, f)) / 1024 ** 3
            print("  [LARGE] %s (%.2f GB)", f, gb)
    else:
        safe_workers = 1  # unused but defined
    
    # ── Shared IPC objects (created once, reused for both batches) ────────────
    manager       = multiprocessing.Manager()
    launch_lock   = manager.Lock()
    mem_semaphore = manager.Semaphore(safe_workers)
    stop_flag = multiprocessing.Value('b', False)
    if stop_event is not None:
        def _sync_stop():
            stop_event.wait()        # blocks until GUI hits Stop
            stop_flag.value = True
            print("MASIC stop flag set — workers will exit after current poll")
        threading.Thread(target=_sync_stop, daemon=True).start()

    def _run_batch(file_list: list[str], max_workers: int, stagger: int) -> list:
        if not file_list:
            return []
        pfunc = partial(
            process_masic,
            datapath=input_dir,
            masic_out=output_dir,
            masic_exe=masic_exe,
            masic_params=masic_params,
            stagger_delay=stagger,
        )
        with ProcessPoolExecutor(
            max_workers=max_workers,
            initializer=_pool_initializer,
            initargs=(launch_lock, mem_semaphore, stop_flag),
        ) as executor:
            futures = {executor.submit(pfunc, f): f for f in file_list}
            results = []
            for fut in as_completed(futures):
                if stop_flag.value:
                    executor.shutdown(wait=False, cancel_futures=True)
                    break
                results.append(fut.result())
            return results

    start = time.time()

    all_results: list = []
    if normal_files:
        print("Normal batch: %d file(s), %d worker(s)", len(normal_files), workers)
        all_results += _run_batch(normal_files, workers, WORKER_STAGGER_DELAY)

    if large_files:
        print("Large batch : %d file(s), %d worker(s)", len(large_files), safe_workers)
        all_results += _run_batch(large_files, safe_workers, WORKER_STAGGER_DELAY * 2)

    manager.shutdown()

    # ── Summarise ─────────────────────────────────────────────────────────────
    elapsed = time.time() - start
    successful, failed = [], []
    skipped = list(files_already_done)

    print("=" * 60 + "\nPROCESSING SUMMARY\n" + "=" * 60)
    for basename, success, message in all_results:
        if success:
            if message and "Skipped" in message:
                skipped.append(basename)
                print("[SKIPPED] %s", basename)
            else:
                successful.append(basename)
                print("[SUCCESS] %s", basename)
        else:
            failed.append(basename)
            print("[FAILED]  %s — %s", basename, message)

    print(
        "Total: %d | Done: %d | New: %d | Failed: %d | Elapsed: %.1f min",
        len(msraw_files), len(files_already_done),
        len(successful), len(failed), elapsed / 60,
    )
    return successful, failed, skipped