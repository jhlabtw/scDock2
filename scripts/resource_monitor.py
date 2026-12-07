"""Peak GPU / system memory per step, for module2's and module3's timing reports.

GPU: nvidia-smi memory.used of the busiest GPU (whole card, so it includes other processes such
as the DiffDock NIM container); "n/a" without nvidia-smi. System: MemTotal - MemAvailable from
/proc/meminfo (whole machine). Sampled every 5 s and at each step's start/end, so short peaks
can be missed.
"""

import os
import shutil
import subprocess
import threading
import time

SAMPLE_SECONDS = 5
MIB_PER_GIB = 1024


def _visible_gpu_indices():
    """GPU indices in CUDA_VISIBLE_DEVICES, or None (all GPUs)."""
    value = os.environ.get("CUDA_VISIBLE_DEVICES")
    if value is None or value.strip() == "":
        return None
    parts = [p.strip() for p in value.split(",") if p.strip()]
    if not parts or not all(p.isdigit() for p in parts):
        return None
    return {int(p) for p in parts}


def query_gpus():
    """Visible NVIDIA GPUs as dicts, or None without nvidia-smi."""
    if shutil.which("nvidia-smi") is None:
        return None
    try:
        out = subprocess.run(
            ["nvidia-smi", "--query-gpu=index,name,memory.used,memory.total",
             "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=10, check=True,
        ).stdout
    except (subprocess.SubprocessError, OSError):
        return None
    visible = _visible_gpu_indices()
    gpus = []
    for line in out.strip().splitlines():
        fields = [f.strip() for f in line.split(",")]
        if len(fields) != 4:
            continue
        try:
            index, used, total = int(fields[0]), float(fields[2]), float(fields[3])
        except ValueError:
            continue
        gpus.append({"index": index, "name": fields[1], "used_mib": used, "total_mib": total})
    if visible is not None and any(g["index"] in visible for g in gpus):
        gpus = [g for g in gpus if g["index"] in visible]
    return gpus or None


def system_memory_gib():
    """(used, total) GiB, or (None, None) without /proc/meminfo."""
    try:
        info = {}
        with open("/proc/meminfo") as f:
            for line in f:
                key, value = line.split(":", 1)
                info[key] = float(value.split()[0])  # kB
        total = info["MemTotal"] / 1024 ** 2
        return total - info["MemAvailable"] / 1024 ** 2, total
    except (OSError, KeyError, ValueError):
        return None, None


def cpu_cores():
    """CPU cores this process may use."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count()


def format_gib(value):
    return "n/a" if value is None else f"{value:.2f} GiB"


class ResourceMonitor:

    def __init__(self, interval=SAMPLE_SECONDS):
        self.interval = interval
        self.samples = []  # (time, GPU GiB, system GiB)
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._thread = None
        self.gpus = query_gpus()

    def _sample(self):
        now = time.perf_counter()
        gpus = query_gpus() if self.gpus is not None else None
        gpu_used = max(g["used_mib"] for g in gpus) / MIB_PER_GIB if gpus else None
        sys_used, _ = system_memory_gib()
        with self._lock:
            self.samples.append((now, gpu_used, sys_used))
        return now

    def _run(self):
        while not self._stop.wait(self.interval):
            self._sample()

    def start(self):
        self._sample()
        self._thread = threading.Thread(target=self._run, name="resource-monitor", daemon=True)
        self._thread.start()
        return self

    def stop(self):
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=self.interval + 15)
        self._sample()

    def mark(self):
        """Sample now; returns the time.perf_counter() timestamp."""
        return self._sample()

    def peak(self, start, end):
        with self._lock:
            window = [s for s in self.samples if start <= s[0] <= end]
        gpu = [s[1] for s in window if s[1] is not None]
        sysmem = [s[2] for s in window if s[2] is not None]
        return (max(gpu) if gpu else None, max(sysmem) if sysmem else None)

    def format_peak(self, start, end):
        gpu, sysmem = self.peak(start, end)
        return f"peak GPU {format_gib(gpu)} | peak system {format_gib(sysmem)}"

    def hardware_summary(self):
        if self.gpus:
            names = {}
            for g in self.gpus:
                key = (g["name"], g["total_mib"])
                names[key] = names.get(key, 0) + 1
            gpu = ", ".join(f"{name} ({total / MIB_PER_GIB:.1f} GiB) x{n}"
                            for (name, total), n in names.items())
        else:
            gpu = "GPU not detected (no nvidia-smi)"
        _, total = system_memory_gib()
        ram = "RAM n/a" if total is None else f"{total:.1f} GiB RAM"
        return f"{gpu} | {cpu_cores()} CPU cores | {ram}"
