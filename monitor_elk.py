import os
import re
import time
from collections import deque

INFO_FILE  = "INFO.OUT"
ELK_INPUT  = "elk.in"

# Only convergence-relevant lines from INFO.OUT
INFO_PATTERN = re.compile(
    r"Loop number"
    r"|RMS change in Kohn-Sham potential"
    r"|Absolute change in total energy"
    r"|^\s*total energy\s*:"
    r"|^\s*Fermi\s*:"
    r"|Density of states at Fermi energy"
    r"|Estimated (?:in)?direct band gap"
    r"|Time \(CPU seconds\)",
    re.IGNORECASE,
)

INPUT_KEYS = [
    "tasks", "ngridk", "nempty", "spinpol", "xctype",
    "rgkmax", "maxscl", "epsengy", "epspot", "swidth",
    "reducebf", "autolinengy", "lmaxapw", "sppath",
]
INPUT_KEYS_LOWER = {k.lower() for k in INPUT_KEYS}

# --- helpers ---------------------------------------------------------------

def read_input_params(path):
    """Grab selected key/value blocks from elk.in."""
    if not os.path.exists(path):
        return {}
    with open(path, "r", errors="ignore") as f:
        lines = [l.rstrip() for l in f]

    params, i = {}, 0
    while i < len(lines):
        key = lines[i].strip().lower()
        if key in INPUT_KEYS_LOWER:
            vals, j = [], i + 1
            while j < len(lines):
                nxt = lines[j].strip()
                if not nxt:
                    if vals:
                        break
                    j += 1
                    continue
                if nxt.startswith(("#", "!")):
                    j += 1
                    continue
                if re.match(r"^[A-Za-z][A-Za-z0-9_]*$", nxt):
                    break                          # looks like a new key
                vals.append(nxt)
                j += 1
            params[key] = " ".join(vals) if vals else "(flag)"
            i = j
        else:
            i += 1
    return params


class Tail:
    """Read only newly-appended lines, keeping partial lines in a buffer."""
    def __init__(self, path):
        self.path, self.pos, self.buf = path, 0, ""

    def read_new_lines(self):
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
        self.buf = parts[-1]                       # last (possibly partial) line
        return parts[:-1], reset


def parse_convergence(matched):
    """Return ((rms_val, rms_target), (dE_val, dE_target)) from the log."""
    rms = de = None
    for line in reversed(matched):
        if rms is None:
            m = re.search(r"RMS change.*?:\s*([-\d.Ee+]+)\s*\(\s*([-\d.Ee+]+)\s*\)", line)
            if m:
                rms = (float(m.group(1)), float(m.group(2)))
        if de is None:
            m = re.search(
                r"Absolute change in total energy.*?:\s*([-\d.Ee+]+)\s*\(\s*([-\d.Ee+]+)\s*\)",
                line,
            )
            if m:
                de = (float(m.group(1)), float(m.group(2)))
        if rms and de:
            break
    return rms, de


# --- main ------------------------------------------------------------------

def main():
    print(f"Waiting for {INFO_FILE} ...")
    while not os.path.exists(INFO_FILE):
        time.sleep(1)

    tail = Tail(INFO_FILE)
    matched = deque(maxlen=80)
    last_input_mtime = -1
    first_draw = True

    while True:
        try:
            new_lines, reset = tail.read_new_lines()
            if reset:
                matched.clear()
            for line in new_lines:
                if INFO_PATTERN.search(line):
                    matched.append(line.rstrip())

            input_mtime = os.path.getmtime(ELK_INPUT) if os.path.exists(ELK_INPUT) else 0
            draw = bool(new_lines) or input_mtime != last_input_mtime or first_draw
            if input_mtime != last_input_mtime:
                last_input_mtime = input_mtime

            if draw:
                first_draw = False
                params = read_input_params(ELK_INPUT)

                os.system("cls" if os.name == "nt" else "clear")
                print("=" * 78)
                print(f" ELK MONITOR   |   {time.strftime('%Y-%m-%d %H:%M:%S')}")
                print("=" * 78)

                print(f"\n[Input parameters — {ELK_INPUT}]")
                if params:
                    for k in INPUT_KEYS:
                        if k in params:
                            print(f"   {k:12s} = {params[k]}")
                else:
                    print(f"   ({ELK_INPUT} not found)")

                print(f"\n[Convergence — {INFO_FILE}]")
                rms, de = parse_convergence(matched)
                if rms:
                    ok = rms[0] < rms[1]
                    print(f"   RMS change       : {rms[0]:.6e}  (target {rms[1]:.1e})  "
                          f"[{'CONVERGED' if ok else 'running'}]")
                if de:
                    ok = de[0] < de[1]
                    print(f"   |ΔE total energy|: {de[0]:.6e}  (target {de[1]:.1e})  "
                          f"[{'CONVERGED' if ok else 'running'}]")
                print()

                for item in matched:
                    low = item.lower()
                    if "rms change" in low or "absolute change" in low:
                        print(f"\033[93m{item}\033[0m")   # yellow – criteria
                    elif "loop number" in low:
                        print(f"\033[96m{item}\033[0m")   # cyan   – loop header
                    elif "error" in low or "warning" in low:
                        print(f"\033[91m{item}\033[0m")   # red    – genuine issues
                    else:
                        print(item)
                print()

            time.sleep(1)

        except KeyboardInterrupt:
            print("\nMonitoring stopped.")
            break
        except Exception as exc:
            print(f"\nAn error occurred while reading file: {exc}")
            time.sleep(2)


if __name__ == "__main__":
    main()
