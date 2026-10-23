import os
import re
import time
import matplotlib.pyplot as plt

INFO_FILE = "INFO.OUT"
ELK_INPUT = "elk.in"

# --- regexes ---------------------------------------------------------------
RE_LOOP = re.compile(r"Loop number\s*:\s*(\d+)")
RE_RMS  = re.compile(r"RMS change in Kohn-Sham potential.*?:\s*([-\d.Ee+]+)\s*\(\s*([-\d.Ee+]+)\s*\)")
RE_DE   = re.compile(r"Absolute change in total energy.*?:\s*([-\d.Ee+]+)\s*\(\s*([-\d.Ee+]+)\s*\)")
RE_TE   = re.compile(r"^\s*total energy\s*:\s*([-\d.Ee+]+)")

# --- read targets from elk.in ---------------------------------------------
def read_targets(elk_in):
    t = {"rms": None, "de": None}
    if not os.path.exists(elk_in):
        return t
    with open(elk_in, "r", errors="ignore") as f:
        lines = [l.strip() for l in f]
    for i, ln in enumerate(lines):
        low = ln.lower()
        if low.startswith("epsengy") and i + 1 < len(lines):
            try: t["de"] = float(lines[i + 1].split()[0])
            except ValueError: pass
        elif low.startswith("epspot") and i + 1 < len(lines):
            try: t["rms"] = float(lines[i + 1].split()[0])
            except ValueError: pass
    return t

# --- incremental tail reader ----------------------------------------------
class Tail:
    def __init__(self, path):
        self.path, self.pos, self.buf = path, 0, ""
    def read(self):
        if not os.path.exists(self.path):
            return [], False
        reset = os.path.getsize(self.path) < self.pos
        if reset:
            self.pos, self.buf = 0, ""
        with open(self.path, "r", errors="ignore") as f:
            f.seek(self.pos)
            new = f.read()
            self.pos = f.tell()
        self.buf += new
        parts = self.buf.split("\n")
        self.buf = parts[-1]              # keep partial last line
        return parts[:-1], reset

# --- per-loop convergence accumulator -------------------------------------
class Tracker:
    def __init__(self):
        self.reset()
    def reset(self):
        self.loops = {"rms": [], "de": [], "te": []}
        self.vals  = {"rms": [], "de": [], "te": []}
        self.current = 0
        self.target_rms = None
        self.target_de  = None
    def update(self, line):
        m = RE_LOOP.search(line)
        if m:
            self.current = int(m.group(1)); return
        if not self.current:
            return
        m = RE_RMS.search(line)
        if m:
            self._set("rms", float(m.group(1)))
            self.target_rms = float(m.group(2)); return
        m = RE_DE.search(line)
        if m:
            self._set("de", float(m.group(1)))
            self.target_de = float(m.group(2)); return
        m = RE_TE.match(line)
        if m:
            self._set("te", float(m.group(1))); return
    def _set(self, key, val):
        if self.loops[key] and self.loops[key][-1] == self.current:
            self.vals[key][-1] = val          # re-print / restart of same loop
        else:
            self.loops[key].append(self.current)
            self.vals[key].append(val)

# --- figure setup ----------------------------------------------------------
def make_plot():
    fig, (ax_rms, ax_de, ax_te) = plt.subplots(3, 1, figsize=(10, 8), sharex=True)
    fig.suptitle("Elk SCF Convergence Monitor", fontsize=12)

    l_rms,   = ax_rms.semilogy([], [], "o-", ms=4, color="#1f77b4")
    l_rms_t, = ax_rms.semilogy([], [], "--", lw=1, color="#1f77b4", label="target")
    ax_rms.set_ylabel("RMS Δv_KS (Ha)")
    ax_rms.grid(True, which="both", alpha=0.3)
    ax_rms.legend(loc="upper right", fontsize=8)

    l_de,   = ax_de.semilogy([], [], "s-", ms=4, color="#ff7f0e")
    l_de_t, = ax_de.semilogy([], [], "--", lw=1, color="#ff7f0e", label="target")
    ax_de.set_ylabel("|ΔE_total| (Ha)")
    ax_de.grid(True, which="both", alpha=0.3)
    ax_de.legend(loc="upper right", fontsize=8)

    l_te, = ax_te.plot([], [], "^-", ms=4, color="#2ca02c")
    ax_te.set_ylabel("E_total (Ha)")
    ax_te.set_xlabel("SCF loop")
    ax_te.grid(True, alpha=0.3)

    plt.tight_layout()
    return fig, (l_rms, l_rms_t, l_de, l_de_t, l_te)

def refresh_plot(fig, lines, trk):
    l_rms, l_rms_t, l_de, l_de_t, l_te = lines

    # RMS panel
    l_rms.set_data(trk.loops["rms"], trk.vals["rms"])
    if trk.loops["rms"] and trk.target_rms:
        x = trk.loops["rms"]
        l_rms_t.set_data([x[0], x[-1]], [trk.target_rms] * 2)
    else:
        l_rms_t.set_data([], [])

    # ΔE panel
    l_de.set_data(trk.loops["de"], trk.vals["de"])
    if trk.loops["de"] and trk.target_de:
        x = trk.loops["de"]
        l_de_t.set_data([x[0], x[-1]], [trk.target_de] * 2)
    else:
        l_de_t.set_data([], [])

    # E_total panel
    l_te.set_data(trk.loops["te"], trk.vals["te"])

    for ax in fig.axes:
        ax.relim(); ax.autoscale_view()

    fig.canvas.draw_idle()
    fig.canvas.flush_events()

# --- main ------------------------------------------------------------------
def main():
    plt.ion()
    fig, lines = make_plot()

    trk = Tracker()
    tail = Tail(INFO_FILE)

    tgt = read_targets(ELK_INPUT)
    trk.target_rms, trk.target_de = tgt["rms"], tgt["de"]

    print(f"Waiting for {INFO_FILE}...")
    while not os.path.exists(INFO_FILE):
        if not plt.fignum_exists(fig.number):
            return
        plt.pause(0.5)

    last_mtime = os.path.getmtime(ELK_INPUT) if os.path.exists(ELK_INPUT) else 0

    while True:
        if not plt.fignum_exists(fig.number):
            print("Plot closed, exiting.")
            break
        try:
            new_lines, reset = tail.read()
            if reset:
                trk.reset()

            for ln in new_lines:
                trk.update(ln)

            # re-read targets if elk.in was edited
            if os.path.exists(ELK_INPUT):
                mtime = os.path.getmtime(ELK_INPUT)
                if mtime != last_mtime:
                    last_mtime = mtime
                    t = read_targets(ELK_INPUT)
                    if t["rms"] is not None: trk.target_rms = t["rms"]
                    if t["de"]  is not None: trk.target_de  = t["de"]

            refresh_plot(fig, lines, trk)
            plt.pause(0.5)

        except KeyboardInterrupt:
            print("Stopped.")
            break
        except Exception as e:
            print(f"[monitor] {e}")
            time.sleep(1)

if __name__ == "__main__":
    main()
