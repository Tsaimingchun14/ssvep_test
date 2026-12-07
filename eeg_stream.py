"""
LSL EEG stream receiver (rolling buffer) + stream diagnostics. Self-contained, no car code.

CLI:
  python eeg_stream.py --list                         # list LSL streams on the network
  python eeg_stream.py --monitor --stream Cygnus      # live per-channel quality + alpha power
  python eeg_stream.py --monitor --mock               # same, with synthetic EEG
"""

import argparse
import threading
import time

import numpy as np

try:
    from pylsl import StreamInlet, resolve_streams
    HAS_PYLSL = True
except ImportError:
    HAS_PYLSL = False


def list_streams(wait_time=1.5):
    if not HAS_PYLSL:
        raise RuntimeError("pylsl not installed: pip install pylsl")
    return resolve_streams(wait_time=wait_time)


class EEGReceiver:
    """
    Pulls an LSL stream in a background thread into a rolling buffer.

    get_buffer() -> float32 array (n_channels, buffer_seconds * sample_rate), newest sample last.
    In mock mode, generates noise + 10 Hz alpha, plus an SSVEP at `mock_freq` when it is set
    (set it from the GUI to simulate the user looking at a box).
    """

    def __init__(self, stream_name=None, channels=None, buffer_seconds=5.0,
                 mock=False, mock_fs=500, mock_channels=8, retries=5):
        self.mock = mock
        self.buffer_seconds = buffer_seconds
        self.inlet = None
        self.channel_labels = []
        self.mock_freq = None
        self.samples_collected = 0
        self.lock = threading.Lock()
        self.running = True

        if mock:
            self.sample_rate = mock_fs
            n_total = mock_channels
            self.channel_labels = [f"mock{i}" for i in range(n_total)]
            worker = self._mock_worker
        else:
            info = self._resolve(stream_name, retries)
            self.sample_rate = int(round(info.nominal_srate()))
            n_total = info.channel_count()
            self.inlet = StreamInlet(info, max_buflen=int(buffer_seconds) + 5)
            self.channel_labels = self._read_labels(self.inlet, n_total)
            worker = self._lsl_worker
            print(f"[OK] Connected: {info.name()} ({info.type()}), {self.sample_rate} Hz, {n_total} ch")

        self.channels = list(range(n_total)) if channels is None else list(channels)
        bad = [c for c in self.channels if c >= n_total]
        if bad:
            raise ValueError(f"channel index {bad} out of range (stream has {n_total} channels)")
        print("[INFO] Channels used:", ", ".join(f"{c}:{self.channel_labels[c]}" for c in self.channels))

        self.buffer_size = int(self.sample_rate * buffer_seconds)
        self.buffer = np.zeros((len(self.channels), self.buffer_size), dtype=np.float32)
        self.thread = threading.Thread(target=worker, daemon=True)
        self.thread.start()

    # ---------------- connection ----------------
    @staticmethod
    def _resolve(stream_name, retries):
        if not HAS_PYLSL:
            raise RuntimeError("pylsl not installed: pip install pylsl")
        for attempt in range(1, retries + 1):
            streams = [s for s in resolve_streams(wait_time=1.5) if s.nominal_srate() > 0]
            if stream_name:
                match = [s for s in streams if stream_name.lower() in s.name().lower()
                         or stream_name.lower() in s.type().lower()]
            else:
                match = [s for s in streams if s.type().upper() == "EEG"] or streams
            if match:
                return match[0]
            print(f"[INFO] No matching continuous stream yet (attempt {attempt}/{retries})...")
        found = ", ".join(f"{s.name()}({s.nominal_srate():g}Hz)" for s in resolve_streams(wait_time=1.0))
        raise RuntimeError(f"No LSL EEG stream found (name={stream_name!r}). Visible streams: {found or 'none'}. "
                           "Is Cygnus streaming? Same network? Use --mock-eeg to test offline.")

    @staticmethod
    def _read_labels(inlet, n):
        labels = []
        try:
            ch = inlet.info(timeout=2.0).desc().child("channels").child("channel")
            while not ch.empty():
                labels.append(ch.child_value("label") or "?")
                ch = ch.next_sibling()
        except Exception:
            pass
        return labels if len(labels) == n else [f"ch{i}" for i in range(n)]

    # ---------------- workers ----------------
    def _push(self, chunk):
        """chunk: (n_channels_used, k)"""
        k = chunk.shape[1]
        with self.lock:
            if k >= self.buffer_size:
                self.buffer[:] = chunk[:, -self.buffer_size:]
            else:
                self.buffer[:, :-k] = self.buffer[:, k:]
                self.buffer[:, -k:] = chunk
            self.samples_collected += k

    def _lsl_worker(self):
        while self.running:
            try:
                samples, _ = self.inlet.pull_chunk(timeout=0.05, max_samples=512)
            except Exception as e:
                print(f"[WARN] LSL pull failed: {e}")
                time.sleep(0.1)
                continue
            if samples:
                self._push(np.asarray(samples, dtype=np.float32)[:, self.channels].T)
            else:
                time.sleep(0.005)

    def _mock_worker(self):
        fs, n_ch = self.sample_rate, len(self.channels)
        rng = np.random.default_rng()
        weights = rng.uniform(0.5, 1.0, (n_ch, 1))       # per-channel SSVEP strength
        k = fs // 20                                      # 50 ms chunks
        t = 0.0
        while self.running:
            tt = t + np.arange(k) / fs
            x = rng.normal(0, 10, (n_ch, k))              # broadband noise (uV)
            x += 1.0 * np.sin(2 * np.pi * 10 * tt)        # weak background alpha
            if self.mock_freq:
                x += 2.5 * weights * np.sin(2 * np.pi * self.mock_freq * tt)
            self._push(x.astype(np.float32))
            t += k / fs
            time.sleep(k / fs)

    # ---------------- API ----------------
    def is_ready(self):
        return self.samples_collected >= self.buffer_size

    def get_buffer(self):
        with self.lock:
            return self.buffer.copy()

    def close(self):
        self.running = False
        if self.inlet is not None:
            try:
                self.inlet.close_stream()
            except Exception:
                pass


# ====================================================================
# CLI diagnostics
# ====================================================================
def _cmd_list():
    streams = list_streams()
    if not streams:
        print("[WARN] No LSL streams found. Is Cygnus streaming? Same network?")
        return
    for i, s in enumerate(streams):
        kind = "continuous" if s.nominal_srate() > 0 else "marker(0Hz)"
        print(f"[{i}] name={s.name():<20} type={s.type():<8} {s.nominal_srate():7.1f} Hz  "
              f"{s.channel_count():3d} ch  {kind}  host={s.hostname()}")


def _cmd_monitor(args):
    chans = [int(c) for c in args.channels.split(",")] if args.channels else None
    rx = EEGReceiver(args.stream, chans, buffer_seconds=2.0, mock=args.mock)
    fs = rx.sample_rate
    while not rx.is_ready():
        time.sleep(0.1)
    print("Close your eyes for ~10 s: alpha (8-13 Hz) power on occipital channels should jump.\n")
    labels = [rx.channel_labels[c] for c in rx.channels]
    print("std(uV) per channel: " + " ".join(f"{l[:6]:>7}" for l in labels) + "   alpha  alpha/beta")
    try:
        while True:
            x = rx.get_buffer()
            x = x - x.mean(axis=1, keepdims=True)
            std = x.std(axis=1)
            f = np.fft.rfftfreq(x.shape[1], 1 / fs)
            psd = (np.abs(np.fft.rfft(x * np.hanning(x.shape[1]), axis=1)) ** 2).mean(0)
            alpha = psd[(f >= 8) & (f <= 13)].mean()
            beta = psd[(f > 13) & (f <= 30)].mean()
            flags = []
            if np.any(std < 0.1):
                flags.append("FLAT:" + ",".join(l for l, s in zip(labels, std) if s < 0.1))
            if np.any(std > 200):
                flags.append("NOISY:" + ",".join(l for l, s in zip(labels, std) if s > 200))
            print("                     " + " ".join(f"{s:7.1f}" for s in std)
                  + f"   {alpha:9.1f}  {alpha / (beta + 1e-9):6.2f}  " + " ".join(flags))
            time.sleep(0.5)
    except KeyboardInterrupt:
        pass
    finally:
        rx.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="LSL EEG stream tools")
    p.add_argument("--list", action="store_true", help="list LSL streams")
    p.add_argument("--monitor", action="store_true", help="live signal quality monitor")
    p.add_argument("--stream", default=None, help="stream name/type keyword, e.g. Cygnus")
    p.add_argument("--channels", default=None, help="comma-separated channel indices (default all)")
    p.add_argument("--mock", action="store_true", help="synthetic EEG")
    a = p.parse_args()
    if a.monitor:
        _cmd_monitor(a)
    else:
        _cmd_list()
