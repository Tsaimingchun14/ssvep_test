"""
SSVEP 3-class signal test (no car).

Shows 3 flickering boxes (LEFT / FORWARD / RIGHT), classifies live EEG with CCA,
and runs a cued test session that reports how well the 3 classes can be told apart.

Usage:
  python ssvep_test.py                         # real LSL stream (auto-detect)
  python ssvep_test.py --stream Cygnus --channels 0,1,2,3,4,5,6,7
  python ssvep_test.py --mock-eeg              # offline check; hover mouse over a box = "looking" at it
  python ssvep_test.py --analyze recordings/ssvep_XXXX.npz   # re-analyze a saved session

Keys:  SPACE = start cued session   F = toggle fullscreen   ESC = quit
"""

import argparse
import random
import sys
import threading
import time
from collections import Counter, deque
from pathlib import Path

import numpy as np
from scipy.signal import butter, filtfilt, iirnotch

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from eeg_stream import EEGReceiver  # noqa: E402

CLASSES = ["LEFT", "FORWARD", "RIGHT"]
PAD_S = 1.0          # extra history filtered along with each window (reduces filter edge effects)
LATENCY_S = 0.15     # visual pathway delay skipped at trial onset in analysis


# ====================================================================
# Classifier: bandpass + notch + downsample + CCA against sin/cos refs
# ====================================================================
class SSVEPClassifier:
    def __init__(self, fs, freqs, harmonics=3, band=(6.0, 50.0), notch=60.0, target_fs=250):
        self.fs = fs
        self.freqs = list(freqs)
        self.harmonics = harmonics
        self.dec = max(1, int(fs // target_fs))
        self.fs_ds = fs / self.dec
        nyq = fs / 2
        self.b, self.a = butter(4, [band[0] / nyq, band[1] / nyq], btype="band")
        self.bn, self.an = iirnotch(notch, 30, fs) if notch < nyq else (None, None)
        self._ref_cache = {}

    def preprocess(self, seg):
        """seg: (C, T) raw at fs -> (C, T/dec) filtered and downsampled."""
        x = seg - seg.mean(axis=1, keepdims=True)
        x = filtfilt(self.b, self.a, x, axis=1)
        if self.bn is not None:
            x = filtfilt(self.bn, self.an, x, axis=1)
        return x[:, :: self.dec]

    def _refs(self, n):
        if n not in self._ref_cache:
            t = np.arange(n) / self.fs_ds
            self._ref_cache[n] = [
                np.column_stack([fn(2 * np.pi * h * f * t)
                                 for h in range(1, self.harmonics + 1) for fn in (np.sin, np.cos)])
                for f in self.freqs
            ]
        return self._ref_cache[n]

    @staticmethod
    def _cca(X, Y):
        """Largest canonical correlation between X (n, p) and Y (n, q)."""
        X = X - X.mean(0)
        Y = Y - Y.mean(0)
        qx, _ = np.linalg.qr(X)
        qy, _ = np.linalg.qr(Y)
        return float(np.linalg.svd(qx.T @ qy, compute_uv=False)[0])

    def scores_pre(self, x):
        """x: preprocessed (C, n) -> CCA correlation per target frequency."""
        return np.array([self._cca(x.T, r) for r in self._refs(x.shape[1])])

    def scores_raw(self, seg, window_s):
        """seg: raw (C, T) covering window_s + padding -> scores on the last window_s seconds."""
        x = self.preprocess(seg)
        return self.scores_pre(x[:, -int(window_s * self.fs_ds):])


# ====================================================================
# Live classification thread (keeps heavy math out of the render loop)
# ====================================================================
class LiveClassifier(threading.Thread):
    def __init__(self, receiver, clf, window_s, step_s=0.25, vote=3):
        super().__init__(daemon=True)
        self.receiver, self.clf, self.window_s, self.step_s = receiver, clf, window_s, step_s
        self.scores = np.zeros(len(clf.freqs))
        self.pred = None
        self.history = deque(maxlen=vote)
        self.lock = threading.Lock()
        self.running = True

    def run(self):
        n = int((self.window_s + PAD_S) * self.receiver.sample_rate)
        while self.running:
            if self.receiver.is_ready():
                seg = self.receiver.get_buffer()[:, -n:]
                try:
                    s = self.clf.scores_raw(seg, self.window_s)
                    self.history.append(int(np.argmax(s)))
                    voted = Counter(self.history).most_common(1)[0][0]
                    with self.lock:
                        self.scores, self.pred = s, voted
                except Exception as e:  # e.g. flat signal -> singular QR
                    print(f"[WARN] classify failed: {e}")
            time.sleep(self.step_s)

    def get(self):
        with self.lock:
            return self.scores.copy(), self.pred


# ====================================================================
# Offline analysis of cued epochs
# ====================================================================
def analyze(epochs, labels, fs, freqs, trial_s, harmonics=3):
    clf = SSVEPClassifier(fs, freqs, harmonics=harmonics)
    labels = np.asarray(labels)
    pre = [clf.preprocess(e) for e in epochs]
    start = int((PAD_S + LATENCY_S) * clf.fs_ds)
    lines = []

    windows = [w for w in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0) if w <= trial_s - LATENCY_S + 1e-9]
    tgt = labels < len(CLASSES)
    lines.append(f"Trials: {tgt.sum()} target" + (f", {(~tgt).sum()} rest" if (~tgt).any() else ""))
    lines.append(f"Chance = {100 / len(CLASSES):.0f}%")
    best = None
    for w in windows:
        n = int(w * clf.fs_ds)
        sc = np.array([clf.scores_pre(x[:, start:start + n]) for x in pre])
        pred = sc.argmax(1)
        acc = (pred[tgt] == labels[tgt]).mean() * 100 if tgt.any() else float("nan")
        line = f"window {w:>3.1f}s : acc {acc:5.1f}%  | mean max-corr target {sc[tgt].max(1).mean():.3f}"
        if (~tgt).any():
            line += f" / rest {sc[~tgt].max(1).mean():.3f}"
        lines.append(line)
        best = (w, pred, sc)

    # confusion matrix for the longest window
    w, pred, _ = best
    cm = np.zeros((len(CLASSES), len(CLASSES)), dtype=int)
    for t, p in zip(labels[tgt], pred[tgt]):
        cm[t, p] += 1
    lines.append(f"Confusion ({w:.1f}s window)  rows=true, cols=pred  " + " ".join(f"{c[:3]:>4}" for c in CLASSES))
    for i, c in enumerate(CLASSES):
        lines.append(f"   {c:<8} " + " ".join(f"{v:>4}" for v in cm[i]))
    return lines


# ====================================================================
# GUI
# ====================================================================
def run_gui(args):
    import pygame

    freqs = [float(f) for f in args.freqs.split(",")]
    assert len(freqs) == 3, "--freqs needs 3 values: left,forward,right"
    chans = [int(c) for c in args.channels.split(",")] if args.channels else None

    buffer_s = max(args.trial, args.window) + PAD_S + 0.5
    receiver = EEGReceiver(args.stream, chans, buffer_seconds=buffer_s, mock=args.mock_eeg)
    chans = receiver.channels
    fs = receiver.sample_rate
    clf = SSVEPClassifier(fs, freqs, harmonics=args.harmonics)
    print(f"[INFO] Filling {buffer_s:.1f}s buffer...")
    while not receiver.is_ready():
        time.sleep(0.1)
    live = LiveClassifier(receiver, clf, args.window)
    live.start()

    pygame.init()
    size = (1280, 720)
    flags = pygame.SCALED | (pygame.FULLSCREEN if args.fullscreen else 0)
    try:
        screen = pygame.display.set_mode(size, flags, vsync=1)
    except pygame.error:
        print("[WARN] vsync unavailable; flicker timing may jitter")
        screen = pygame.display.set_mode(size, flags)
    pygame.display.set_caption("SSVEP 3-class test")
    font = pygame.font.SysFont(None, 34)
    small = pygame.font.SysFont("monospace", 18)
    clock = pygame.time.Clock()

    W, H, B = size[0], size[1], args.box
    centers = [(B // 2 + 60, H // 2), (W // 2, B // 2 + 40), (W - B // 2 - 60, H // 2)]
    rects = [pygame.Rect(cx - B // 2, cy - B // 2, B, B) for cx, cy in centers]

    state = "free"
    seq, idx, t_state = [], 0, 0.0
    epochs, labels, summary = [], [], []
    n_samp_epoch = int((args.trial + PAD_S) * fs)
    t0 = time.perf_counter()
    frame_dt = deque(maxlen=300)   # precise frame intervals (s) for the fps / dropped-frame readout
    last_flip = t0

    def new_session():
        s = [i for i in range(len(CLASSES)) for _ in range(args.reps)]
        if args.rest:
            s += [len(CLASSES)] * args.reps
        random.shuffle(s)
        return s

    if args.auto_quit:  # test hook: start session immediately, quit when done
        seq, state, t_state = new_session(), "iti", time.perf_counter()

    running = True
    while running:
        now = time.perf_counter()
        for ev in pygame.event.get():
            if ev.type == pygame.QUIT or (ev.type == pygame.KEYDOWN and ev.key == pygame.K_ESCAPE):
                running = False
            elif ev.type == pygame.KEYDOWN and ev.key == pygame.K_f:
                pygame.display.toggle_fullscreen()
            elif ev.type == pygame.KEYDOWN and ev.key == pygame.K_SPACE and state in ("free", "done"):
                seq, idx, epochs, labels, summary = new_session(), 0, [], [], []
                state, t_state = "iti", now

        # ---- session state machine ----
        if state == "iti" and now - t_state >= args.iti:
            state, t_state = "trial", now
        elif state == "trial" and now - t_state >= args.trial:
            epochs.append(receiver.get_buffer()[:, -n_samp_epoch:].copy())
            labels.append(seq[idx])
            idx += 1
            if idx >= len(seq):
                summary = analyze(epochs, labels, fs, freqs, args.trial, args.harmonics)
                print("\n".join(["", "=" * 60] + summary + ["=" * 60]))
                save_session(epochs, labels, fs, freqs, chans, args)
                state = "done"
            else:
                state, t_state = "iti", now
        if receiver.mock:  # simulate gaze: cued box during a session, else box under the mouse
            if state in ("iti", "trial"):
                c = seq[idx]
            else:
                mp = pygame.mouse.get_pos()
                c = next((i for i, r in enumerate(rects) if r.collidepoint(mp)), None)
            receiver.mock_freq = freqs[c] if c is not None and c < len(CLASSES) else None

        if args.auto_quit and state == "done":
            running = False

        # ---- draw ----
        screen.fill((0, 0, 0))
        t = now - t0
        for i, (r, f) in enumerate(zip(rects, freqs)):
            phase = np.sin(2 * np.pi * f * t)
            if args.wave == "square":
                lum = 255 if phase >= 0 else 0
            else:
                lum = int(127.5 * (1 + phase))
            pygame.draw.rect(screen, (lum, lum, lum), r)

        scores, pred = live.get()
        show_feedback = state not in ("iti", "trial")  # no live feedback during cued trials
        for i, r in enumerate(rects if show_feedback else []):
            # score bar under each box
            bar_w = int(min(scores[i] / 0.6, 1.0) * B)
            by = r.bottom + 12
            pygame.draw.rect(screen, (60, 60, 60), (r.x, by, B, 14))
            pygame.draw.rect(screen, (0, 200, 0) if pred == i else (0, 110, 200), (r.x, by, bar_w, 14))
            screen.blit(small.render(f"{CLASSES[i]} {freqs[i]:g}Hz r={scores[i]:.2f}", True, (200, 200, 200)),
                        (r.x, by + 18))
            if pred == i:
                pygame.draw.rect(screen, (0, 255, 0), r.inflate(16, 16), 4)

        cue = seq[idx] if state in ("iti", "trial") else None
        if cue is not None and cue < len(CLASSES):
            pygame.draw.rect(screen, (255, 0, 0), rects[cue].inflate(36, 36), 6)

        # center fixation + status text
        cx, cy = W // 2, H // 2 + 40
        pygame.draw.line(screen, (120, 120, 120), (cx - 12, cy), (cx + 12, cy), 2)
        pygame.draw.line(screen, (120, 120, 120), (cx, cy - 12), (cx, cy + 12), 2)
        if state == "free":
            msg = "Free mode - look at a box.  SPACE = start cued test"
        elif state in ("iti", "trial"):
            name = CLASSES[cue] if cue < len(CLASSES) else "REST (look at +)"
            what = "get ready" if state == "iti" else "RECORDING"
            msg = f"Trial {idx + 1}/{len(seq)}  {name}  - {what}"
        else:
            msg = "Done - see results below (also printed).  SPACE = run again"
        txt = font.render(msg, True, (255, 255, 0))
        screen.blit(txt, txt.get_rect(center=(cx, cy + 50)))
        for k, line in enumerate(summary):
            screen.blit(small.render(line, True, (220, 220, 220)), (W // 2 - 300, cy + 90 + k * 20))
        if len(frame_dt) > 10:
            med = float(np.median(frame_dt))
            drops = sum(dt > 1.5 * med for dt in frame_dt)
            screen.blit(small.render(f"{1 / med:6.1f} fps (median)  dropped {drops}/{len(frame_dt)}",
                                     True, (100, 100, 100)), (8, H - 24))

        pygame.display.flip()
        clock.tick(500)  # vsync paces us; this is just a cap if vsync is not honored
        t_flip = time.perf_counter()
        frame_dt.append(t_flip - last_flip)
        last_flip = t_flip

    live.running = False
    receiver.close()
    pygame.quit()


def save_session(epochs, labels, fs, freqs, chans, args):
    out = HERE / "recordings"
    out.mkdir(exist_ok=True)
    path = out / f"ssvep_{time.strftime('%Y%m%d_%H%M%S')}.npz"
    np.savez(path, epochs=np.stack(epochs), labels=np.array(labels), fs=fs, freqs=np.array(freqs),
             channels=np.array(chans), trial_s=args.trial, pad_s=PAD_S)
    print(f"[OK] Saved {path}")


def main():
    p = argparse.ArgumentParser(description="SSVEP 3-class distinguishability test")
    p.add_argument("--stream", default=None, help="LSL stream name keyword (e.g. Cygnus)")
    p.add_argument("--channels", default=None, help="stream channel indices, e.g. 0,1,2,3,4,5,6,7 (default: all)")
    p.add_argument("--freqs", default="12,10,15", help="flicker Hz for left,forward,right")
    p.add_argument("--wave", choices=["square", "sine"], default="square")
    p.add_argument("--window", type=float, default=2.0, help="live classification window (s)")
    p.add_argument("--harmonics", type=int, default=3)
    p.add_argument("--trial", type=float, default=4.0, help="cued trial length (s)")
    p.add_argument("--iti", type=float, default=2.0, help="gap before each trial (s)")
    p.add_argument("--reps", type=int, default=5, help="trials per class")
    p.add_argument("--rest", action="store_true", help="also add REST trials (look at center)")
    p.add_argument("--box", type=int, default=220, help="box size in px")
    p.add_argument("--fullscreen", action="store_true")
    p.add_argument("--mock-eeg", action="store_true", help="synthetic EEG; SSVEP follows the cue / box under the mouse")
    p.add_argument("--analyze", default=None, help="re-analyze a saved .npz and exit")
    p.add_argument("--auto-quit", action="store_true", help=argparse.SUPPRESS)
    args = p.parse_args()

    if args.analyze:
        d = np.load(args.analyze)
        print("\n".join(analyze(list(d["epochs"]), d["labels"], int(d["fs"]), d["freqs"],
                                float(d["trial_s"]), args.harmonics)))
        return
    run_gui(args)


if __name__ == "__main__":
    main()
