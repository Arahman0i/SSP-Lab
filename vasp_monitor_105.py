#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
vasp_monitor.py (v2) - monitor, verify and summarise VASP jobs (Python stdlib only).

Usage
-----
  python vasp_monitor.py                  # scan ./ recursively (1 job -> detail view, many -> table)
  python vasp_monitor.py run1 run2/bands  # specific directories (or OUTCAR paths)
  python vasp_monitor.py -w 10            # live mode, refresh every 10 s
  python vasp_monitor.py -d               # force detailed view for every job
  python vasp_monitor.py --csv out.csv --json out.json
  python vasp_monitor.py --tail 10        # also show the last 10 lines of each OUTCAR
  python vasp_monitor.py --pending        # also list directories that have inputs but no OUTCAR/log yet

Evidence used to decide the status of a job (a job is declared CRASHED when ANY of these says so)
-----------------------------------------------------------------------------------------------
  1. VASP error boxes ("EEEEEEE RRRRRR ..." banner) and known fatal lines in OUTCAR and in the
     scheduler logs (stdout.txt, log.<id>.out/err, slurm-<id>.out, *.o<id> ...)
  2. a "... ended at" line in time.txt although OUTCAR has no "General timing" block (or exit code != 0)
  3. scheduler state (squeue / sacct / qstat) FAILED, CANCELLED, TIMEOUT, OUT_OF_MEMORY, ...
Other checks: CHGCAR completeness for ICHARG>=10, POTCAR/POSCAR species order, missing input files,
NCORE/KPAR vs core count, MAGMOM length, INCAR vs echoed OUTCAR values, ENCUT vs ENMAX, convergence
(SCF, forces, pressure, volume), expected output files, truncated vasprun.xml, imaginary phonon modes ...
"""
import argparse, csv, glob, json, math, os, re, shutil, subprocess, sys, time
from collections import deque

# ============================================================== tag list (typo detection)
KNOWN_TAGS = set("""
ADDGRID AEXX AGGAC AGGAX ALDAC ALGO AMIN AMIX AMIX_MAG ANDERSEN_PROB APACO BMIX BMIX_MAG CSHIFT DEPER DIPOL DQ
EBREAK EDIFF EDIFFG EFERMI EFIELD EMAX EMIN ENAUG ENCUT ENCUTFOCK ENCUTGW ENCUTGWSOFT ENINI EPSILON FERDO FERWE
GGA GGA_COMPAT HFSCREEN HFSCREENC IALGO IBAND IBRION ICHARG ICHAIN ICORELEVEL IDIPOL IGPAR IMAGES IMIX INCREM INIMIX
INIWAV ISIF ISMEAR ISPIN ISTART ISYM IVDW IWAVPR JACOBIAN KBLOCK KGAMMA KPAR KPOINT_BSE KSPACING LADDER LAECHG LASPH
LASYNC LBERRY LCALCEPS LCALCPOL LCHARG LCLIMB LCORR LDAU LDAUJ LDAUL LDAUPRINT LDAUTYPE LDAUU LDIAG LDIPOL LDNEB
LELF LEPSILON LGAMMA LHARTREE LHFCALC LMAXMIX LMAXPAW LMAXTAU LMETAGGA LMIXTAU LNABLA LNEBCELL LNONCOLLINEAR LOPTICS
LORBIT LORBMOM LPARD LPEAD LPLANE LREAL LSCALAPACK LSCALU LSEPB LSEPK LSORBIT LSPIRAL LSUBROT LTANGENTOLD LTHOMAS
LUSE_VDW LVDW LVDW_EWALD LVHAR LVTOT LWAVE MAGMOM MAXMIX MDALGO METAGGA MIXFIRST NBANDS NBANDSGW NBANDSO NBANDSV
NBLK NBLOCK NCORE NCRPA NEDOS NELECT NELM NELMDL NELMIN NFREE NGX NGXF NGY NGYF NGZ NGZF NKRED NKREDX NKREDY NKREDZ
NLSPLINE NOMEGA NOMEGAR NPAR NPPSTR NSIM NSW NUPDOWN NWRITE OMEGAMAX OMEGAMIN OMEGATL PARAM1 PARAM2 PHON_LBOSE
PHON_NSTRUCT PHON_NTLIST PHON_TLIST PMASS POMASS POTIM PREC PSTRESS RWIGS SAXIS SCALEE SCISSOR SIGMA SMASS SMEARINGS
SPRING SYMPREC SYSTEM TEBEG TEEND TIME VDW_A1 VDW_A2 VDW_C6 VDW_CNRADIUS VDW_CUTOFF VDW_D VDW_R0 VDW_RADIUS VDW_S6
VDW_S8 VDW_SR VOSKOWN WEIMIN LANGEVIN_GAMMA LANGEVIN_GAMMA_L LDUMMY NUCIND LHYPERFINE LNMR_SYM_RED LWRITE_MMN_AMN
""".split())

INCAR_SHOW = ["SYSTEM", "PREC", "ENCUT", "EDIFF", "EDIFFG", "ISPIN", "MAGMOM", "ISMEAR", "SIGMA", "ALGO", "NELM",
              "IBRION", "ISIF", "NSW", "POTIM", "ICHARG", "ISTART", "LORBIT", "NEDOS", "LDAU", "LDAUU", "LDAUJ",
              "LDAUL", "LHFCALC", "IVDW", "LOPTICS", "LEPSILON", "NCORE", "NPAR", "KPAR", "NSIM", "LREAL",
              "LWAVE", "LCHARG"]


# ============================================================== small helpers
def num(s, default=None):
    if s is None:
        return default
    m = re.match(r"\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?)", str(s))
    if not m:
        return default
    try:
        return float(m.group(1).replace("D", "E").replace("d", "e"))
    except ValueError:
        return default


def ibool(v):
    return v is not None and v.strip().strip(".").upper() in ("T", "TRUE")


def fmt_t(sec):
    if sec is None:
        return "n/a"
    sec = int(round(sec))
    d, r = divmod(sec, 86400)
    h, r = divmod(r, 3600)
    m, s = divmod(r, 60)
    if d:
        return "%dd %02dh %02dm" % (d, h, m)
    if h:
        return "%dh %02dm %02ds" % (h, m, s)
    if m:
        return "%dm %02ds" % (m, s)
    return "%ds" % s


def fnum(x, f="%.3e", na="n/a"):
    return na if x is None else f % x


def mean(v):
    v = list(v)
    return sum(v) / len(v) if v else None


def tail_text(path, nbytes=65536):
    try:
        size = os.path.getsize(path)
        with open(path, "rb") as f:
            f.seek(max(0, size - nbytes))
            return f.read().decode("utf-8", "ignore")
    except OSError:
        return ""


def fsize(path):
    try:
        return os.path.getsize(path)
    except OSError:
        return -1


def mtime_of(path):
    try:
        return os.path.getmtime(path)
    except OSError:
        return None


# ============================================================== input-file parsers
def parse_incar(path):
    out = {}
    if not os.path.isfile(path):
        return out
    with open(path, "r", errors="ignore") as f:
        text = f.read().replace("\\\r\n", " ").replace("\\\n", " ")
    for raw in text.splitlines():
        line = re.split(r"[!#]", raw, 1)[0]
        for stmt in line.split(";"):
            if "=" in stmt:
                k, v = stmt.split("=", 1)
                k = k.strip().upper()
                if k:
                    out[k] = v.strip()
    return out


def parse_kpoints(path):
    try:
        with open(path, "r", errors="ignore") as f:
            L = [l.strip() for l in f.read().splitlines()]
        if len(L) < 3:
            return None
        n = int(L[1].split()[0])
        c = L[2][:1].lower()
        info = {"mode": "explicit", "grid": None, "shift": None, "n": n}
        if c == "l":
            info["mode"] = "line"
        elif c == "a":
            info["mode"] = "auto"
        elif c in ("g", "m") and n == 0:
            info["mode"] = "Gamma" if c == "g" else "Monkhorst"
            info["grid"] = [int(x) for x in L[3].split()[:3]]
            if len(L) > 4:
                info["shift"] = [num(x, 0.0) for x in L[4].split()[:3]]
        return info
    except (OSError, ValueError, IndexError):
        return None


def det3(v):
    return (v[0][0] * (v[1][1] * v[2][2] - v[1][2] * v[2][1])
            - v[0][1] * (v[1][0] * v[2][2] - v[1][2] * v[2][0])
            + v[0][2] * (v[1][0] * v[2][1] - v[1][1] * v[2][0]))


def parse_poscar_lines(L):
    """Parse POSCAR/CONTCAR/CHGCAR header lines. 'end' = index of the first line after the coordinates."""
    try:
        scale = float(L[1].split()[0])
        vec = [[float(x) for x in L[i].split()[:3]] for i in (2, 3, 4)]
        if scale < 0:
            scale = (abs(scale) / abs(det3(vec))) ** (1.0 / 3.0)
        vec = [[x * scale for x in r] for r in vec]
        t = L[5].split()
        if t and not re.match(r"^-?\d", t[0]):
            names, counts, idx = t, [int(x) for x in L[6].split()], 7
        else:
            names, counts, idx = None, [int(x) for x in t], 6
        n = sum(counts)
        free = None
        if L[idx].strip()[:1].lower() == "s":
            idx += 1
            free = []
            for i in range(n):
                fl = L[idx + 1 + i].split()[3:6]
                free.append(any(x.upper().startswith("T") for x in fl))
            if all(free):
                free = None
        end = idx + 1 + n
        return {"lat": vec, "names": names, "counts": counts, "n": n, "free": free, "end": end}
    except (ValueError, IndexError):
        return None


def parse_poscar(path):
    try:
        with open(path, "r", errors="ignore") as f:
            return parse_poscar_lines(f.read().splitlines())
    except OSError:
        return None


_POT_CACHE = {}
POT_FUNCT = {"PAW_PBE": "PBE", "PAW_GGA": "PW91", "PAW": "LDA", "PAW_LDA": "LDA", "PAW_RPBE": "RPBE",
             "PAW_PW91": "PW91", "US": "US-LDA", "US_GGA": "US-PW91"}


def parse_potcar(path):
    try:
        key = (os.path.getsize(path), os.path.getmtime(path))
    except OSError:
        return None
    if path in _POT_CACHE and _POT_CACHE[path][0] == key:
        return _POT_CACHE[path][1]
    els, fam = [], None
    try:
        with open(path, "rb") as f:
            for raw in f:
                if b"VRHFIN" in raw:
                    m = re.search(rb"VRHFIN\s*=\s*([A-Za-z]+)\s*:", raw)
                    if m:
                        els.append(m.group(1).decode())
                elif fam is None and b"TITEL" in raw:
                    m = re.search(rb"TITEL\s*=\s*(\S+)", raw)
                    if m:
                        fam = m.group(1).decode()
    except OSError:
        return None
    res = {"elements": els, "family": fam, "funct": POT_FUNCT.get(fam, fam)}
    _POT_CACHE[path] = (key, res)
    return res


def lat_params(v):
    nr = [math.sqrt(sum(x * x for x in r)) for r in v]

    def ang(i, j):
        d = sum(x * y for x, y in zip(v[i], v[j])) / (nr[i] * nr[j])
        return math.degrees(math.acos(max(-1.0, min(1.0, d))))
    return nr[0], nr[1], nr[2], ang(1, 2), ang(0, 2), ang(0, 1), abs(det3(v))


_CHG_CACHE = {}


def check_chgcar(path, poscar):
    """Validate a CHGCAR. Returns (level, message). Cached on (size, mtime)."""
    try:
        st = os.stat(path)
    except OSError:
        return "FAIL", "CHGCAR cannot be accessed (broken symlink?)"
    key = (st.st_size, st.st_mtime, poscar["n"] if poscar else None)
    if path in _CHG_CACHE and _CHG_CACHE[path][0] == key:
        return _CHG_CACHE[path][1]
    res = _check_chgcar(path, st.st_size, poscar)
    _CHG_CACHE[path] = (key, res)
    return res


def _check_chgcar(path, size, poscar):
    if size == 0:
        return "FAIL", "CHGCAR exists but is EMPTY (0 bytes)"
    with open(path, "rb") as f:
        head = f.read(2 * 1024 * 1024)
    blines = head.split(b"\n")
    L = [b.decode("utf-8", "ignore") for b in blines]
    cp = parse_poscar_lines(L)
    if not cp:
        return "FAIL", "CHGCAR header is unreadable or truncated (%.1f kB)" % (size / 1024.0)
    j = cp["end"]
    while j < len(L) and not L[j].strip():
        j += 1
    try:
        ng = [int(x) for x in L[j].split()[:3]]
        ngrid = ng[0] * ng[1] * ng[2]
    except (ValueError, IndexError):
        return "FAIL", "CHGCAR has no valid FFT-grid line (file truncated within the header?)"
    msgs = []
    if poscar and cp["n"] != poscar["n"]:
        return "FAIL", "CHGCAR belongs to a different structure: %d atoms vs %d in POSCAR" % (cp["n"], poscar["n"])
    if poscar:
        d = max(abs(a - b) for r1, r2 in zip(cp["lat"], poscar["lat"]) for a, b in zip(r1, r2))
        if d > 1e-3:
            msgs.append("CHGCAR cell differs from POSCAR (max |da| = %.4f A): not the same structure" % d)
    offset = sum(len(b) + 1 for b in blines[:j + 1])
    if size > 600 * 1024 * 1024:   # too large to count exactly: size heuristic only
        if size < 14 * ngrid:
            return "FAIL", "CHGCAR looks truncated: %.0f MB for a %dx%dx%d grid" % (size / 1e6, ng[0], ng[1], ng[2])
    else:
        count, carry = 0, b""
        with open(path, "rb") as f:
            f.seek(offset)
            while count < ngrid:
                chunk = f.read(8 * 1024 * 1024)
                if not chunk:
                    break
                parts = (carry + chunk).split()
                if chunk[-1:] not in (b" ", b"\n", b"\r", b"\t"):
                    carry = parts.pop() if parts else b""
                else:
                    carry = b""
                count += len(parts)
            if count < ngrid and carry:
                count += 1
        if count < ngrid:
            return "FAIL", ("CHGCAR is INCOMPLETE: %d of %d grid values present (%dx%dx%d, %.1f MB); it was probably "
                            "copied before the SCF run finished" % (count, ngrid, ng[0], ng[1], ng[2], size / 1e6))
    if "augmentation occupancies" not in tail_text(path, 600000):
        msgs.append("no PAW 'augmentation occupancies' block at the end of CHGCAR (file may be cut after the grid data)")
    if msgs:
        return "WARN", "; ".join(msgs)
    return "OK", "CHGCAR complete (%dx%dx%d grid, %d atoms, %.1f MB)" % (ng[0], ng[1], ng[2], cp["n"], size / 1e6)


# ============================================================== VASP message boxes
RE_DASH = re.compile(r"^\s*-{20,}\s*$")
RE_ART = re.compile(r"^[A-Z#!\s]+$")


class BoxCollector:
    """Collect VASP '|  ... |' message boxes (ERROR / WARNING banners) line by line."""

    def __init__(self):
        self.state = 0     # 0 idle, 1 after a dashed line, 2 inside a box
        self.lines = []

    def feed(self, line):
        s = line.strip()
        if s[:3] == "---" and RE_DASH.match(line):
            out = self._finish() if self.state == 2 else None
            self.state, self.lines = 1, []
            return out
        if s[:1] == "|" and s[-1:] == "|":
            if self.state in (1, 2):
                self.state = 2
                self.lines.append(s.strip("|").strip())
            return None
        out = self._finish() if self.state == 2 else None
        self.state = 0
        return out

    def flush(self):
        out = self._finish() if self.state == 2 else None
        self.state = 0
        return out

    def _finish(self):
        lines, self.lines = self.lines, []
        art_err = any("EEEEEEE" in l for l in lines)
        art_warn = any("GGGG" in l and "II" in l for l in lines)
        msg, refuse = [], False
        for l in lines:
            if not l:
                continue
            if "REFUSE TO CONTINUE" in l:
                refuse = True
                continue
            if RE_ART.match(l):
                continue
            msg.append(l)
        text = re.sub(r"\s+", " ", " ".join(msg)).strip()
        if not text:
            return None
        if art_err or refuse or text.startswith("ERROR"):
            kind = "error"
        elif art_warn:
            kind = "warning"
        else:
            kind = "box"
        return kind, text


# message classification: (regex, level, short text, hint)   level "NSCF" = INFO for dos/bands, else WARN
RULES = [
    (r"charge density could not be read", "FAIL",
     "VASP aborted: charge density could not be read from CHGCAR (ICHARG>=10 needs a valid CHGCAR)",
     "copy the CHGCAR of a COMPLETED SCF run (same structure) into this directory before starting"),
    (r"chargedensity file is incomplete", "WARN", "VASP: CHGCAR is incomplete",
     "re-copy CHGCAR after the SCF job has finished"),
    (r"while reading WAVECAR|plane wave coefficients changed", "FAIL", "WAVECAR incompatible with this run",
     "delete WAVECAR or set ISTART=0 (ENCUT, cell or k-points changed)"),
    (r"WAVECAR not read", "INFO", "WAVECAR not read (fresh start)", None),
    (r"stress and forces are not correct", "NSCF", "VASP: stress and forces are not correct", None),
    (r"For optimal performance we recommend to set", "INFO", "NCORE not set (VASP performance hint)",
     "set NCORE to a divisor of the cores per node (e.g. 4) and benchmark"),
    (r"highest band is occupied", "WARN", "NBANDS too small: highest band is occupied", "increase NBANDS"),
    (r"ZBRENT: fatal", "FAIL", "line search failed (ZBRENT)",
     "restart from CONTCAR; reduce POTIM or try IBRION=1/3"),
    (r"Sub-Space-Matrix is not hermitian", "FAIL", "subspace matrix not hermitian", "try ALGO=Normal/All; check geometry"),
    (r"EDDDAV: Call to ZHEGV failed|EDDRMM: call to ZHEGV failed", "FAIL", "diagonalisation failed (ZHEGV)",
     "try ALGO=All/Normal; check geometry/POTCAR"),
    (r"BRMIX: very serious problems", "FAIL", "charge mixing failed (BRMIX)", "lower AMIX/BMIX; check structure and MAGMOM"),
    (r"VERY BAD NEWS", "FAIL", "VASP internal error (VERY BAD NEWS)", "read the message printed next to it in OUTCAR/stdout"),
    (r"internal error in subroutine IBZKPT|different class of lattices", "FAIL",
     "k-mesh incompatible with lattice symmetry", "use a Gamma-centred mesh or adapt the grid"),
    (r"RHOSYG internal error", "FAIL", "symmetry error (RHOSYG)", "lower SYMPREC or set ISYM=0"),
    (r"Error reading item", "FAIL", "unreadable INCAR/POSCAR/KPOINTS entry", "check the tag named in the message"),
    (r"Inconsistent Bravais lattice types", "WARN", "k-mesh vs lattice symmetry", "use a Gamma-centred grid"),
    (r"distance between some ions is very small", "WARN", "atoms are very close", "check POSCAR"),
]
RULES_C = [(re.compile(a, re.I), b, c, d) for a, b, c, d in RULES]
PROBLEM_SUBSTR = ["ZBRENT: fatal", "VERY BAD NEWS", "Sub-Space-Matrix is not hermitian", "EDDDAV: Call to ZHEGV",
                  "EDDRMM: call to ZHEGV", "BRMIX: very serious", "internal error in subroutine", "RHOSYG internal error",
                  "Error reading item", "Your highest band is occupied", "Inconsistent Bravais lattice",
                  "distance between some ions is very small", "charge density could not be read"]
RE_PROBLEM = re.compile("|".join(re.escape(p) for p in PROBLEM_SUBSTR) + r"|^\s*WARNING")
NSCF_TYPES = ("dos", "bands")


def classify_msg(kind, text, ctype):
    for rx, lvl, short_t, hint in RULES_C:
        if rx.search(text):
            if lvl == "NSCF":
                if ctype in NSCF_TYPES:
                    return "INFO", "forces/stress are not meaningful in non-SCF runs (expected VASP warning)", None
                return "WARN", "VASP: stress and forces are not correct", "check ICHARG / non-SCF settings"
            return lvl, short_t, hint
    lvl = {"error": "FAIL", "logfatal": "FAIL", "warning": "WARN", "box": "INFO"}.get(kind, "WARN")
    return lvl, text[:220], None


# ============================================================== OUTCAR parser (incremental)
RE_ITER = re.compile(r"Iteration\s+(\d+)\(\s*(\d+)\)")
RE_RMS = re.compile(r"rms\(total\)\s*=\s*([-\d.Ee+]+)")
RE_DE = re.compile(r"total energy-change\s*\(2\. order\)\s*:\s*([-\d.Ee+]+)")
RE_TOTEN = re.compile(r"free\s+energy\s+TOTEN\s*=\s*([-\d.Ee+]+)\s*eV")
RE_E0 = re.compile(r"energy\s+without entropy\s*=\s*([-\d.Ee+]+)\s+energy\(sigma->0\)\s*=\s*([-\d.Ee+]+)")
RE_FORCE = re.compile(r"^\s*[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s+([-\d.Ee+]+)\s*$")
RE_PRESS = re.compile(r"external pressure =\s*([-\d.Ee+]+)\s*kB\s+Pullay stress =\s*([-\d.Ee+]+)")
RE_VOL = re.compile(r"volume of cell :\s+([\d.]+)")
RE_LOOPP = re.compile(r"LOOP\+:\s+cpu time\s+([\d.]+):\s+real time\s+([\d.]+)")
RE_LOOP = re.compile(r"LOOP:\s+cpu time\s+([\d.]+):\s+real time\s+([\d.]+)")
RE_MAG = re.compile(r"number of electron\s+([\d.]+)\s+magnetization\s+([-\d.]+)")
RE_EF = re.compile(r"E-fermi :\s+([-\d.]+)")
RE_BAND = re.compile(r"^\s*(\d+)\s+([-\d.]+)\s+([\d.]+)\s*$")
RE_IMAG = re.compile(r"\d+\s+f/i=\s+([\d.]+)\s+THz\s+[\d.]+\s+2PiTHz\s+([\d.]+)\s+cm-1")
RE_CPU = re.compile(r"Total CPU time used \(sec\):\s*([\d.]+)")
RE_ELAPSED = re.compile(r"Elapsed time \(sec\):\s*([\d.]+)")
RE_MEM = re.compile(r"Maximum memory used \(kb\):\s*([\d.]+)")
RE_START = re.compile(r"executed on\s+\S+\s+date\s+(\d{4})\.(\d\d)\.(\d\d)\s+(\d\d):(\d\d):(\d\d)")
RE_CORES = re.compile(r"running\s+(?:on\s+)?(\d+)\s+(?:total cores|mpi-ranks)")
RE_NCORE = re.compile(r"distr:\s+one band on\s+NCORE=?\s*(\d+)\s+cores,\s+(\d+)\s+groups")
RE_KPAR = re.compile(r"distrk:\s+each k-point on\s+(\d+)\s+cores,\s+(\d+)\s+groups")
RE_ECHO = re.compile(r"^\s*(ISPIN|ISMEAR|EDIFFG|EDIFF|NSW|IBRION|ISIF|NELM|ENCUT|NEDOS|ICHARG|LORBIT|POTIM)"
                     r"\s*=\s*([^\s;]+)")


class OutcarParser:
    def __init__(self):
        self.free_mask = None
        self.reset()

    def reset(self):
        self.version = self.start = self.cores = self.ncore = self.kpar = None
        self.enmax, self.elements, self.ions_per_type = [], [], None
        self.nions = self.nkpts = self.nbands = self.nelect = None
        self.echo = {}
        self.cur_ionic = self.cur_elec = 0
        self.in_final = self.want_e0 = self.in_force = False
        self.force_norms = []
        self.rms_pending = self.de_pending = None
        self.recent = deque(maxlen=8)
        self.steps = {}
        self.scf_ok = set()
        self.ionic_converged = self.finished = False
        self.cpu_total = self.elapsed = self.maxmem = None
        self.loop_ionic, self.loop_elec = [], deque(maxlen=30)
        self.vols, self.press = [], None
        self.lat_first = self.lat_last = self.lat_buf = None
        self.magmom = self.efermi = None
        self.eig, self.eig_done, self.eig_on = None, None, False
        self.msgs = {}          # text -> [count, kind]
        self.box = BoxCollector()
        self.imag, self.nmodes = [], 0
        self.flags = set()
        self.nlines = 0

    def S(self):
        return self.steps.setdefault(self.cur_ionic, {})

    def add_msg(self, kind, text):
        d = self.msgs.setdefault(text[:300], [0, kind])
        d[0] += 1
        if kind == "error":
            d[1] = "error"

    def pending_box(self):
        """Message of a box that was still open at the end of the file (e.g. job died inside it)."""
        out = self.box._finish() if self.box.state == 2 and self.box.lines else None
        return out

    def feed(self, line):
        line = line.rstrip("\r")
        self.nlines += 1

        st = line.lstrip()
        if st[:1] == "|" or st[:3] == "---" or self.box.state:
            res = self.box.feed(line)
            if res:
                self.add_msg(*res)
            if st[:1] == "|":
                return

        # ---- header region (before the first ionic iteration) ----------------------------------
        if self.cur_ionic == 0:
            if self.version is None and line.startswith(" vasp."):
                self.version = line.split()[0]
            m = RE_START.search(line)
            if m and self.start is None:
                y, mo, d, h, mi, s = [int(x) for x in m.groups()]
                try:
                    self.start = time.mktime((y, mo, d, h, mi, s, 0, 0, -1))
                except (OverflowError, ValueError):
                    pass
            m = RE_CORES.search(line)
            if m and self.cores is None:
                self.cores = int(m.group(1))
            m = RE_NCORE.search(line)
            if m:
                self.ncore = int(m.group(1))
            m = RE_KPAR.search(line)
            if m:
                self.kpar = int(m.group(2))
            if "ENMAX" in line:
                m = re.search(r"ENMAX\s*=\s*([\d.]+);", line)
                if m:
                    self.enmax.append(float(m.group(1)))
            if "VRHFIN" in line:
                m = re.search(r"VRHFIN\s*=\s*([A-Za-z]+)\s*:", line)
                if m:
                    self.elements.append(m.group(1))
            if "ions per type" in line:
                m = re.search(r"ions per type =\s*([\d\s]+)$", line)
                if m:
                    self.ions_per_type = [int(x) for x in m.group(1).split()]
            for key, attr in (("NIONS", "nions"), ("NKPTS", "nkpts"), ("NBANDS", "nbands")):
                if key in line:
                    m = re.search(key + r"\s*=\s*(\d+)", line)
                    if m and getattr(self, attr) is None:
                        setattr(self, attr, int(m.group(1)))
            if "NELECT" in line:
                m = re.search(r"NELECT\s*=\s*([\d.]+)", line)
                if m and self.nelect is None:
                    self.nelect = float(m.group(1))
            m = RE_ECHO.match(line)
            if m:
                self.echo.setdefault(m.group(1), m.group(2))
                if m.group(1) == "ISMEAR":
                    ms = re.search(r"SIGMA\s*=\s*([-\d.Ee+]+)", line)
                    if ms:
                        self.echo.setdefault("SIGMA", ms.group(1))

        # ---- lattice block collector ----------------------------------------------------------
        if self.lat_buf is not None:
            p = line.split()
            try:
                self.lat_buf.append([float(x) for x in p[:3]])
                if len(p) < 6:
                    raise ValueError
            except ValueError:
                self.lat_buf = None
            else:
                if len(self.lat_buf) == 3:
                    if self.lat_first is None:
                        self.lat_first = self.lat_buf
                    self.lat_last = self.lat_buf
                    self.lat_buf = None
            return
        if "direct lattice vectors" in line:
            self.lat_buf = []
            return

        # ---- eigenvalue block (gap) -----------------------------------------------------------
        if self.eig_on:
            mb = RE_BAND.match(line)
            if mb:
                e, occ = float(mb.group(2)), float(mb.group(3))
                g = self.eig
                if occ > 0.5:
                    g["vbm"] = max(g["vbm"], e)
                else:
                    g["cbm"] = min(g["cbm"], e)
                g["n"] += 1
                return
            if (not line.strip() or "k-point" in line or "band No." in line or "spin component" in line):
                return
            self.eig_on = False

        # ---- SCF / ionic bookkeeping ----------------------------------------------------------
        if "Iteration" in line:
            m = RE_ITER.search(line)
            if m:
                self.cur_ionic, self.cur_elec = int(m.group(1)), int(m.group(2))
                self.in_final = self.in_force = False
                self.S()["nelec"] = self.cur_elec
                return

        if "aborting loop because EDIFF is reached" in line:
            self.scf_ok.add(self.cur_ionic)
            return
        if "reached required accuracy" in line:
            self.ionic_converged = True
            return
        if "General timing and accounting" in line:
            self.finished = True
            return
        if "Total CPU time used" in line:
            m = RE_CPU.search(line)
            if m:
                self.cpu_total = float(m.group(1))
            return
        if "Elapsed time (sec)" in line:
            m = RE_ELAPSED.search(line)
            if m:
                self.elapsed = float(m.group(1))
            return
        if "Maximum memory used" in line:
            m = RE_MEM.search(line)
            if m:
                self.maxmem = float(m.group(1))
            return
        if "FREE ENERGIE OF THE ION-ELECTRON SYSTEM" in line:
            self.in_final = True
            return
        if "POSITION" in line and "TOTAL-FORCE" in line:
            self.in_force, self.force_norms = True, []
            return

        if self.in_force:
            m = RE_FORCE.match(line)
            if m:
                fx, fy, fz = float(m.group(1)), float(m.group(2)), float(m.group(3))
                self.force_norms.append(math.sqrt(fx * fx + fy * fy + fz * fz))
                return
            if "total drift:" in line:
                fm = self.free_mask
                vals = [f for i, f in enumerate(self.force_norms)
                        if not (fm and i < len(fm) and not fm[i])]
                if vals:
                    self.S()["maxf"] = max(vals)
                self.in_force, self.force_norms = False, []
                return

        if "external pressure" in line:
            m = RE_PRESS.search(line)
            if m:
                self.press = float(m.group(1))
                self.S()["press"] = self.press
            return
        if "volume of cell" in line:
            m = RE_VOL.search(line)
            if m:
                self.vols.append(float(m.group(1)))
            return
        if "LOOP+" in line:
            m = RE_LOOPP.search(line)
            if m:
                t = float(m.group(2))
                self.loop_ionic.append(t)
                self.S()["time"] = t
            return
        if "LOOP:" in line:
            m = RE_LOOP.search(line)
            if m:
                self.loop_elec.append(float(m.group(2)))
            return
        if "number of electron" in line and "magnetization" in line:
            m = RE_MAG.search(line)
            if m:
                self.magmom = float(m.group(2))
            return
        if "E-fermi" in line:
            m = RE_EF.search(line)
            if m:
                self.efermi = float(m.group(1))
                if self.eig and self.eig["n"]:
                    self.eig_done = self.eig
                self.eig = {"vbm": -1e9, "cbm": 1e9, "n": 0}
                self.eig_on = True
            return
        if "f/i=" in line:
            m = RE_IMAG.search(line)
            if m:
                self.imag.append(float(m.group(2)))
            self.nmodes += 1
            return
        if "THz" in line and "f  =" in line:
            self.nmodes += 1
            return
        if "MACROSCOPIC STATIC DIELECTRIC TENSOR" in line:
            self.flags.add("dielectric")
        if "TOTAL ELASTIC MODULI" in line:
            self.flags.add("elastic")

        m = RE_RMS.search(line)
        if m and not self.in_final:
            self.rms_pending = float(m.group(1))
            return
        m = RE_DE.search(line)
        if m and not self.in_final:
            self.de_pending = abs(float(m.group(1)))
            return
        m = RE_TOTEN.search(line)
        if m:
            val = float(m.group(1))
            if self.in_final:
                self.S()["toten"] = val
                self.want_e0 = True
            else:
                if self.de_pending is not None:
                    self.recent.append((self.cur_ionic, self.cur_elec, self.de_pending, self.rms_pending, val))
                self.rms_pending = self.de_pending = None
            return
        if self.want_e0 and "without entropy" in line:
            m = RE_E0.search(line)
            if m:
                self.S()["e0"] = float(m.group(2))
                self.want_e0 = self.in_final = False
                return
        if RE_PROBLEM.search(line):
            self.add_msg("line", line.strip()[:200])

    @property
    def eig_use(self):
        return self.eig_done if self.eig_on else (self.eig if self.eig and self.eig["n"] else self.eig_done)


# ============================================================== job container
class Job:
    def __init__(self, d):
        self.dir = d
        self.outcar = os.path.join(d, "OUTCAR")
        self.parser = OutcarParser()
        self.pos, self.buf = 0, ""
        self._pos_mtime = "unset"
        self.poscar = None

    def p(self, name):
        return os.path.join(self.dir, name)

    def update(self):
        pm = mtime_of(self.p("POSCAR"))
        if pm != self._pos_mtime:
            self._pos_mtime = pm
            self.poscar = parse_poscar(self.p("POSCAR"))
            self.parser.free_mask = self.poscar["free"] if self.poscar else None
        if not os.path.isfile(self.outcar):
            return
        size = os.path.getsize(self.outcar)
        if size < self.pos:
            self.parser.reset()
            self.pos, self.buf = 0, ""
        while size > self.pos:
            with open(self.outcar, "rb") as f:
                f.seek(self.pos)
                data = f.read(32 * 1024 * 1024)
            if not data:
                break
            self.pos += len(data)
            parts = (self.buf + data.decode("utf-8", "ignore")).split("\n")
            self.buf = parts[-1]
            for ln in parts[:-1]:
                self.parser.feed(ln)


# ============================================================== scheduler logs, time file, scheduler
LOG_GLOBS = ["stdout*", "stderr*", "slurm-*", "*.out", "*.err", "*.o[0-9]*", "*.e[0-9]*", "vasp*.log", "job*.log",
             "log.*", "log*.txt"]
RE_LOGFATAL = re.compile(
    r"forrtl: severe|Segmentation fault|SIGSEGV|BAD TERMINATION|oom[-_ ]kill|out of memory|DUE TO TIME LIMIT"
    r"|CANCELLED AT|srun: error|slurmstepd: error|mpirun noticed that process|Traceback \(most recent"
    r"|MPI_ABORT|Abort\(\d+\)|Primary job\s+terminated|exited on signal|application called MPI_Abort"
    r"|" + "|".join(re.escape(p) for p in PROBLEM_SUBSTR[:9]), re.I)
RE_JOBID_TXT = re.compile(r"SLURM_JOB_ID\s*=\s*(\d+)|PBS_JOBID\s*=\s*(\S+)")
RE_JOBID_NAME = re.compile(r"(?:slurm-|log\.|\.o|\.e|job[._-])(\d{3,})")
RE_RANKS = re.compile(r"running\s+(\d+)\s+mpi-ranks")


def scan_logs(d, ref_mtime):
    files = set()
    for g in LOG_GLOBS:
        files.update(glob.glob(os.path.join(d, g)))
    files = [f for f in files if os.path.isfile(f) and os.path.basename(f) not in ("OUTCAR", "OSZICAR", "time.txt")]
    files.sort(key=os.path.getmtime, reverse=True)
    res = {"files": [], "msgs": [], "reached": False, "jobid": None, "cores": None, "any": bool(files)}
    for f in files[:3]:
        if ref_mtime is not None and os.path.getmtime(f) < ref_mtime - 300:
            continue
        base = os.path.basename(f)
        res["files"].append(base)
        txt = tail_text(f, 3 * 1024 * 1024)
        if res["jobid"] is None:
            m = RE_JOBID_TXT.search(txt)
            if m:
                res["jobid"] = m.group(1) or m.group(2)
            else:
                m = RE_JOBID_NAME.search(base)
                if m:
                    res["jobid"] = m.group(1)
        if "reached required accuracy" in txt:
            res["reached"] = True
        m = RE_RANKS.search(txt)
        if m and res["cores"] is None:
            res["cores"] = int(m.group(1))
        box, seen = BoxCollector(), set()
        for line in txt.splitlines():
            r = box.feed(line)
            if r and (r[1] not in seen):
                seen.add(r[1])
                res["msgs"].append((base, r[0], r[1]))
            if line.lstrip()[:1] != "|" and RE_LOGFATAL.search(line):
                t = line.strip()[:200]
                if t not in seen:
                    seen.add(t)
                    res["msgs"].append((base, "logfatal", t))
        r = box.flush()
        if r and r[1] not in seen:
            res["msgs"].append((base, r[0], r[1]))
    return res


RE_DATE = re.compile(r"([A-Z][a-z]{2})\s+([A-Z][a-z]{2})\s+(\d{1,2})\s+(\d\d:\d\d:\d\d)\s*(AM|PM)?\s*"
                     r"(?:[A-Za-z]{2,5}\s+)?(\d{4})")


def parse_date(s):
    m = RE_DATE.search(s)
    if not m:
        return None
    try:
        if m.group(5):
            t = time.strptime("%s %s %s %s %s" % (m.group(2), m.group(3), m.group(4)[:8], m.group(5), m.group(6)),
                              "%b %d %I:%M:%S %p %Y")
        else:
            t = time.strptime("%s %s %s %s" % (m.group(2), m.group(3), m.group(4), m.group(6)), "%b %d %H:%M:%S %Y")
        return time.mktime(t)
    except (ValueError, OverflowError):
        return None


def parse_timefile(path):
    """Parse a job-script log such as: 'Calculation started at: <date>' / 'Calculation ended at : <date> [exit code N]'."""
    res = {"exists": False, "start": None, "end": None, "ended": False, "rc": None}
    if not os.path.isfile(path):
        return res
    res["exists"] = True
    with open(path, "r", errors="ignore") as f:
        for line in f:
            low = line.lower()
            if "started at" in low:
                res.update(start=parse_date(line), end=None, ended=False, rc=None)
            elif "ended at" in low or "finished at" in low:
                res["ended"] = True
                res["end"] = parse_date(line)
                m = re.search(r"(?:exit|return)\s*(?:code|status)\s*[:=]?\s*(-?\d+)", line, re.I)
                if m:
                    res["rc"] = int(m.group(1))
    return res


_SCHED = {}
SCHED_ACTIVE = ("PENDING", "RUNNING", "COMPLETING", "CONFIGURING", "SUSPENDED", "REQUEUED", "RESIZING")
SCHED_BAD = ("FAILED", "CANCELLED", "TIMEOUT", "OUT_OF_MEMORY", "NODE_FAIL", "BOOT_FAIL", "DEADLINE", "PREEMPTED")


def run_cmd(cmd, timeout=6):
    try:
        p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True, timeout=timeout)
        return p.returncode, p.stdout
    except Exception:
        return None, ""


def scheduler_state(jobid, opt):
    """Ask Slurm (squeue/sacct) or PBS (qstat) about a job id. Returns dict or None. Cached for 20 s."""
    if not jobid or opt.no_scheduler:
        return None
    c = _SCHED.get(jobid)
    if c and time.time() - c[0] < 20:
        return c[1]
    st = None
    if shutil.which("squeue"):
        rc, out = run_cmd(["squeue", "-h", "-j", jobid, "-o", "%T"])
        first = out.strip().split("\n")[0].strip() if out and out.strip() else ""
        if rc == 0 and first:
            st = {"sys": "SLURM", "state": first.upper()}
        elif shutil.which("sacct"):
            rc, out = run_cmd(["sacct", "-X", "-n", "-P", "-j", jobid, "-o", "State,ExitCode,Elapsed"])
            if rc == 0 and out.strip():
                f = out.strip().split("\n")[0].split("|")
                st = {"sys": "SLURM", "state": f[0].split()[0].upper(),
                      "exit": f[1] if len(f) > 1 else None, "elapsed": f[2] if len(f) > 2 else None}
    elif shutil.which("qstat"):
        rc, out = run_cmd(["qstat", "-f", jobid])
        m = re.search(r"job_state\s*=\s*(\w)", out or "")
        if m:
            st = {"sys": "PBS", "state": {"R": "RUNNING", "Q": "PENDING", "H": "PENDING", "W": "PENDING",
                                           "E": "COMPLETING", "F": "COMPLETED"}.get(m.group(1), m.group(1))}
    _SCHED[jobid] = (time.time(), st)
    return st


# ============================================================== analysis
def classify(nsw, ibrion, isif, icharg, kp, incar):
    leps = ibool(incar.get("LEPSILON")) or ibool(incar.get("LCALCEPS"))
    if ibrion in (5, 6, 7, 8):
        if ibrion == 6 and isif >= 3:
            return "phonon", "elastic constants (IBRION=6, ISIF=%d)" % isif
        return "phonon", "phonon / finite differences (IBRION=%d)" % ibrion
    if nsw > 0 and ibrion == 0:
        return "md", "molecular dynamics (IBRION=0)"
    if nsw > 0 and ibrion in (1, 2, 3):
        if isif >= 3:
            return "relax", "variable-cell relaxation (ISIF=%d, IBRION=%d)" % (isif, ibrion)
        return "relax", "ionic relaxation (ISIF=%d, IBRION=%d)" % (isif, ibrion)
    if leps:
        return "static", "dielectric / DFPT (LEPSILON)"
    if icharg >= 10:
        if kp and kp["mode"] == "line":
            return "bands", "band structure, non-SCF (ICHARG=%d, line-mode)" % icharg
        return "dos", "non-SCF / DOS (ICHARG=%d)" % icharg
    if kp and kp["mode"] == "line":
        return "bands", "band structure but ICHARG<10 (self-consistent!)"
    if ibool(incar.get("LOPTICS")):
        return "static", "optics (LOPTICS)"
    if ibool(incar.get("LHFCALC")):
        return "static", "static, hybrid functional"
    return "static", "static SCF"


def analyze(job, now, opt):
    P = job.parser
    incar = parse_incar(job.p("INCAR"))
    kp = parse_kpoints(job.p("KPOINTS"))
    pos = job.poscar
    has_out = os.path.isfile(job.outcar)
    mt_out = mtime_of(job.outcar)
    mt_osz = mtime_of(job.p("OSZICAR"))
    last_write = max([t for t in (mt_out, mt_osz) if t] or [None]) if (mt_out or mt_osz) else None
    age = (now - last_write) if last_write else None
    checks = []

    def add(lvl, msg):
        checks.append((lvl, msg))

    def eff(tag, default=None):
        v = P.echo.get(tag, incar.get(tag))
        return default if v is None else v

    nsw = int(num(eff("NSW"), 0))
    ibrion = int(num(eff("IBRION"), -1 if nsw <= 0 else 0))
    if nsw <= 0 and ibrion not in (5, 6, 7, 8):
        ibrion = -1
    isif = int(num(eff("ISIF"), 0 if ibrion == 0 else 2))
    icharg = int(num(eff("ICHARG"), 2))
    ismear = int(num(eff("ISMEAR"), 1))
    lorbit = int(num(eff("LORBIT"), 0))
    nelm = int(num(eff("NELM"), 60))
    ediff = num(eff("EDIFF"), 1e-4)
    ediffg = num(eff("EDIFFG"), ediff * 10)
    key, label = classify(nsw, ibrion, isif, icharg, kp, incar)
    isrelax, cell = key == "relax", isif >= 3
    t_f = abs(ediffg) if ediffg < 0 else None
    t_e = ediffg if ediffg > 0 else None

    logs = scan_logs(job.dir, mt_out) if (has_out or True) else None
    tinfo = parse_timefile(job.p(opt.timefile))
    sched = scheduler_state(logs["jobid"], opt)
    cores = P.cores or logs["cores"]

    # ---------------- messages from OUTCAR and logs -> classified
    msgs, seen_txt = [], set()

    def push(src, kind, text, count=1):
        lvl, t, hint = classify_msg(kind, text, key)
        k = (lvl, t)
        if k in seen_txt:
            return
        seen_txt.add(k)
        msgs.append((lvl, t, hint, src, count))

    for text, (cnt, kind) in P.msgs.items():
        push("OUTCAR", kind, text, cnt)
    pb = P.pending_box()
    if pb:
        push("OUTCAR", pb[0], pb[1])
    for src, kind, text in logs["msgs"]:
        push(src, kind, text)
    fatal_msgs = [m for m in msgs if m[0] == "FAIL"]

    # ---------------- status
    sstate = sched["state"] if sched else None
    ended_bad = []
    if tinfo["ended"] and not P.finished:
        ended_bad.append("time.txt records the end of the run but OUTCAR has no 'General timing' block")
    if tinfo["rc"] not in (None, 0):
        ended_bad.append("exit code %s recorded in %s" % (tinfo["rc"], opt.timefile))
    if sstate in SCHED_BAD and not P.finished:
        ended_bad.append("scheduler reports %s" % sstate)
    if sstate == "COMPLETED" and not P.finished and has_out:
        ended_bad.append("scheduler reports COMPLETED but OUTCAR has no 'General timing' block")

    if not has_out:
        if sstate == "PENDING":
            status = "QUEUED"
        elif sstate in ("RUNNING", "COMPLETING"):
            status = "STARTING"
        elif fatal_msgs or ended_bad:
            status = "CRASHED"
        else:
            status = "NOT STARTED"
    elif P.finished:
        status = "FINISHED"
    elif fatal_msgs or ended_bad:
        status = "CRASHED" if (sstate not in ("RUNNING", "PENDING") or fatal_msgs) else "RUNNING"
    elif sstate == "PENDING":
        status = "QUEUED"
    elif age is not None and age > opt.stall * 60:
        status = "STALLED"
    else:
        status = "RUNNING"
    finished, running = status == "FINISHED", status in ("RUNNING", "STALLED", "STARTING")

    done = sorted(k for k, s in P.steps.items() if "toten" in s)
    last_done = P.steps[done[-1]] if done else {}

    # ---------------- timing
    elapsed = None
    if P.elapsed is not None:
        elapsed = P.elapsed
    elif tinfo["start"] and tinfo["end"] and tinfo["end"] >= tinfo["start"]:
        elapsed = tinfo["end"] - tinfo["start"]
    elif P.start and last_write:
        e = ((now if status == "RUNNING" else last_write) - P.start)
        if 0 <= e < 3e7:
            elapsed = e
    if elapsed is None and P.loop_ionic:
        elapsed = sum(P.loop_ionic)
    avg_ion = mean(P.loop_ionic[-5:])
    avg_el = mean(P.loop_elec)
    eta = None
    if status == "RUNNING" and avg_ion:
        if key == "md" and nsw > 0:
            eta = ("ETA ~ %s" % fmt_t(max(0, nsw - len(done)) * avg_ion), "exact for MD")
        elif isrelax and nsw > 0:
            eta = ("<= %s" % fmt_t(max(0, nsw - len(done)) * avg_ion), "worst case if NSW is exhausted")
    elif status == "RUNNING" and avg_el and key in ("static", "dos", "bands"):
        eta = ("<= %s" % fmt_t(max(0, nelm - P.cur_elec) * avg_el), "if SCF runs up to NELM")

    # ---------------- pre-flight: input files
    started_any = has_out or logs["any"] or status in ("CRASHED", "RUNNING", "STARTING")
    lvl_missing = "FAIL" if started_any else "WARN"
    need = ["INCAR", "POSCAR", "POTCAR"] + ([] if "KSPACING" in incar else ["KPOINTS"])
    miss = [f for f in need if fsize(job.p(f)) <= 0]
    if miss:
        add(lvl_missing, "missing or empty input file(s): " + ", ".join(miss))
    pot = parse_potcar(job.p("POTCAR")) if fsize(job.p("POTCAR")) > 0 else None
    if pot and pos and pos["names"]:
        pn = [re.split(r"[_/.]", x)[0] for x in pos["names"]]
        if len(pot["elements"]) != len(pn):
            add("FAIL", "POTCAR has %d species (%s) but POSCAR lists %d (%s)" %
                (len(pot["elements"]), " ".join(pot["elements"]), len(pn), " ".join(pn)))
        elif pot["elements"] != pn:
            add("FAIL", "POTCAR order (%s) differs from POSCAR species order (%s)" %
                (" ".join(pot["elements"]), " ".join(pn)))
        else:
            add("OK", "POTCAR species order matches POSCAR (%s), POTCAR functional: %s" %
                (" ".join(pn), pot["funct"]))
    elif pot and pos and not pos["names"]:
        add("INFO", "POSCAR has no species-name line: POTCAR order cannot be verified")

    # ---------------- pre-flight: CHGCAR for continuation / non-SCF runs
    if icharg >= 10 or icharg == 1:
        if fsize(job.p("CHGCAR")) < 0:
            add("FAIL" if started_any else "WARN", "ICHARG=%d needs a CHGCAR but none exists in this directory" % icharg)
        else:
            lvl, msg = check_chgcar(job.p("CHGCAR"), pos)
            add(lvl, msg + (" [ICHARG=%d]" % icharg))

    # ---------------- INCAR sanity
    if incar:
        unknown = sorted(k for k in incar if k not in KNOWN_TAGS)
        if unknown:
            add("WARN", "INCAR tags not in the internal list (VASP silently ignores unknown tags - typo?): " + ", ".join(unknown))
        enc, emax = num(incar.get("ENCUT")), max(P.enmax) if P.enmax else None
        if enc and emax:
            if enc < emax:
                add("WARN", "ENCUT=%g is below max POTCAR ENMAX=%g" % (enc, emax))
            elif cell and enc < 1.3 * emax:
                add("WARN", "cell relaxation with ENCUT=%g < 1.3*ENMAX (%.0f): Pulay stress, restart after relax" % (enc, 1.3 * emax))
            else:
                add("OK", "ENCUT=%g vs POTCAR ENMAX=%g" % (enc, emax))
        if isrelax and ediff > 1e-5:
            add("WARN", "EDIFF=%g is loose for a relaxation (use <= 1E-5, noisy forces otherwise)" % ediff)
        if key == "phonon" and ediff > 1e-6:
            add("WARN", "EDIFF=%g is loose for phonons/elastic (use <= 1E-7)" % ediff)
        if isrelax:
            if "EDIFFG" not in incar:
                add("WARN", "EDIFFG not set: VASP default is an ENERGY criterion (%g eV); set e.g. EDIFFG=-0.01" % ediffg)
            elif ediffg > 0:
                add("INFO", "EDIFFG>0: relaxation stops on energy change (%g eV), not on forces" % ediffg)
            elif abs(ediffg) > 0.05:
                add("INFO", "force criterion |EDIFFG|=%g eV/A is loose" % abs(ediffg))
            if nsw < 20:
                add("INFO", "NSW=%d is small for a relaxation" % nsw)
        if ibool(incar.get("LDAU")):
            ntyp = len(P.ions_per_type) if P.ions_per_type else (len(pos["counts"]) if pos else None)
            if ntyp:
                bad = [k for k in ("LDAUL", "LDAUU", "LDAUJ")
                       if k in incar and len(incar[k].split()) != ntyp]
                if bad:
                    add("FAIL", "LDAU arrays %s length != number of species (%d)" % (", ".join(bad), ntyp))
                else:
                    add("OK", "LDAU arrays match %d species" % ntyp)
        if int(num(eff("ISPIN"), 1)) == 2 and "MAGMOM" in incar:
            try:
                nm = sum(int(t.split("*")[0]) if "*" in t else 1 for t in incar["MAGMOM"].split())
                natoms = P.nions or (pos["n"] if pos else None)
                if natoms and nm != natoms:
                    add("WARN", "MAGMOM has %d entries but the structure has %d atoms" % (nm, natoms))
            except ValueError:
                add("WARN", "MAGMOM could not be parsed")
        if ismear == -5 and key == "bands":
            add("WARN", "ISMEAR=-5 (tetrahedron) is not valid for line-mode band structures: use 0 with small SIGMA")
        if ismear == -5 and isrelax:
            add("WARN", "ISMEAR=-5 for ionic relaxation: forces/stress less reliable (use 0/1 for relax)")
        if ismear == -5 and P.nkpts is not None and P.nkpts < 4:
            add("WARN", "ISMEAR=-5 needs >= 4 k-points (NKPTS=%d)" % P.nkpts)
        if key == "bands" and icharg < 10:
            add("WARN", "line-mode KPOINTS with ICHARG<10: bands are NOT computed from a fixed SCF density")
        if key == "dos":
            if int(num(eff("NEDOS"), 301)) < 1000:
                add("INFO", "NEDOS=%d: consider >=2000 for a smooth DOS" % int(num(eff("NEDOS"), 301)))
            if lorbit < 10 and lorbit not in (1, 2):
                add("INFO", "LORBIT not 10/11: no projected DOS will be written")
        # parallelisation
        ncore_i, kpar_i, npar_i = (int(num(incar.get(k), 0)) or None for k in ("NCORE", "KPAR", "NPAR"))
        if cores:
            if kpar_i and cores % kpar_i:
                add("FAIL", "KPAR=%d does not divide the %d MPI ranks" % (kpar_i, cores))
            else:
                per = cores // (kpar_i or 1)
                if ncore_i and per % ncore_i:
                    add("FAIL", "NCORE=%d does not divide the %d ranks per k-point group" % (ncore_i, per))
                if npar_i and per % npar_i:
                    add("WARN", "NPAR=%d does not divide the %d ranks per k-point group" % (npar_i, per))
            if kpar_i and P.nkpts and kpar_i > P.nkpts:
                add("WARN", "KPAR=%d exceeds NKPTS=%d: idle groups" % (kpar_i, P.nkpts))
            if not ncore_i and not npar_i:
                add("INFO", "NCORE/NPAR not set (%d ranks): VASP default is rarely optimal, benchmark NCORE=2..8" % cores)
    if kp and kp["mode"] == "Monkhorst" and P.lat_first:
        a, b, c, al, be, ga, _ = lat_params(P.lat_first)
        if abs(ga - 120) < 1.0 or abs(al - 120) < 1.0 or abs(be - 120) < 1.0:
            add("WARN", "hexagonal cell with Monkhorst-Pack mesh: use Gamma-centred (breaks symmetry otherwise)")

    # ---------------- process-level evidence and messages
    for e in ended_bad:
        add("FAIL", "process ended abnormally: " + e)
    for lvl, t, hint, src, cnt in msgs:
        txt = t + (" x%d" % cnt if cnt > 1 else "") + (" -> " + hint if hint else "") + \
              (" [in %s]" % src if src != "OUTCAR" else "")
        add(lvl, txt)
    if sstate:
        add("INFO", "scheduler (%s) job %s: %s%s" % (sched["sys"], logs["jobid"], sstate,
                                                       (", exit " + sched["exit"]) if sched.get("exit") else ""))

    # ---------------- run-time checks (need an OUTCAR)
    conv = None
    res = {}
    if has_out:
        diffs = []
        for t in ("ISPIN", "ISMEAR", "NSW", "IBRION", "ISIF", "NELM", "ICHARG", "EDIFF", "EDIFFG", "ENCUT", "NEDOS", "SIGMA"):
            a, b = num(incar.get(t)), num(P.echo.get(t))
            if a is not None and b is not None and abs(a - b) > 1e-9 + 1e-6 * abs(a):
                diffs.append("%s: INCAR=%s, VASP used=%s" % (t, incar[t], P.echo[t]))
        if diffs:
            add("WARN", "INCAR differs from what VASP ran with (edited afterwards?): " + "; ".join(diffs))
        elif incar and P.echo:
            add("OK", "INCAR matches the settings echoed in OUTCAR")
        inc_m = mtime_of(job.p("INCAR"))
        if inc_m and P.start and inc_m > P.start + 5:
            add("INFO", "INCAR is newer than the OUTCAR start time")

        if done:
            unconv = [k for k in done if k not in P.scf_ok]
            capped = [k for k in unconv if P.steps[k].get("nelec", 0) >= nelm]
            if key in NSCF_TYPES:
                add("INFO", "non-SCF run: %d electronic iterations in last step (NELM=%d)" %
                    (last_done.get("nelec", 0), nelm))
            elif unconv:
                lv = "FAIL" if (capped or finished) else "WARN"
                add(lv, "SCF not converged to EDIFF in ionic step(s) %s (NELM=%d)" %
                    (", ".join(str(k) for k in unconv[:6]) + ("..." if len(unconv) > 6 else ""), nelm))
            else:
                add("OK", "SCF converged to EDIFF=%g in all %d completed ionic step(s) (last: %d iterations)" %
                    (ediff, len(done), last_done.get("nelec", 0)))
        elif running and status == "RUNNING":
            add("INFO", "no completed SCF step yet (iteration %d/%d)" % (P.cur_elec, nelm))

        if isrelax:
            mf = last_done.get("maxf")
            reached = P.ionic_converged or logs["reached"]
            if reached:
                conv = True
                add("OK", "ionic relaxation reached required accuracy (EDIFFG=%g)" % ediffg)
            elif finished:
                conv = False
                add("FAIL", "relaxation ended WITHOUT reaching required accuracy: %d/%d ionic steps; "
                            "continue from CONTCAR (cp CONTCAR POSCAR)" % (len(done), nsw))
            elif running:
                add("INFO", "relaxation in progress: ionic step %d/%d" % (len(done), nsw))
            if mf is not None and t_f is not None:
                lv = "OK" if mf < t_f else ("INFO" if running else "WARN")
                add(lv, "max|F| = %.4f eV/A (target %.4f)%s" % (mf, t_f, " [frozen atoms excluded]" if P.free_mask else ""))
            if t_e is not None and len(done) >= 2:
                dE = abs(P.steps[done[-1]]["toten"] - P.steps[done[-2]]["toten"])
                add("OK" if dE < t_e else "INFO", "|dE_ionic| = %.2e eV (target %.1e)" % (dE, t_e))
            if len(done) >= 2 and P.steps[done[-1]]["toten"] > P.steps[done[0]]["toten"] + 1e-3:
                add("WARN", "last free energy is HIGHER than the first (%.5f vs %.5f eV)" %
                    (P.steps[done[-1]]["toten"], P.steps[done[0]]["toten"]))
        if key == "static" and last_done.get("maxf") is not None and last_done["maxf"] > opt.static_ftol:
            add("WARN", "static run but max|F| = %.3f eV/A: structure is not relaxed with THESE settings "
                        "(is POSCAR the relaxed CONTCAR, with the same INCAR/POTCAR/functional?)" % last_done["maxf"])
        if (cell or isrelax) and P.press is not None:
            if cell:
                lv = "OK" if abs(P.press) <= opt.ptol else ("INFO" if running else "WARN")
                add(lv, "external pressure = %.2f kB (|P| <= %.1f kB wanted for cell relax)" % (P.press, opt.ptol))
            else:
                add("INFO", "external pressure = %.2f kB (cell fixed, ISIF=%d)" % (P.press, isif))
        if cell and len(P.vols) >= 2:
            dv = (P.vols[-1] / P.vols[0] - 1) * 100
            if abs(dv) > 5 and finished:
                add("WARN", "volume changed %.1f%%: restart from CONTCAR to remove Pulay-stress error" % dv)
            else:
                add("INFO", "volume change %.2f%% (%.2f -> %.2f A^3)" % (dv, P.vols[0], P.vols[-1]))
        if key == "md" and nsw > 0:
            if finished:
                add("OK" if len(done) >= nsw else "WARN", "MD finished %d/%d steps" % (len(done), nsw))
            else:
                add("INFO", "MD progress %d/%d steps" % (len(done), nsw))
        if key == "phonon" and finished:
            n3 = 3 * P.nions if P.nions else None
            if n3 and P.nmodes and P.nmodes != n3:
                add("WARN", "found %d modes, expected 3N=%d" % (P.nmodes, n3))
            if P.imag:
                add("WARN", "%d imaginary mode(s), largest %.1f cm-1 (small ones near Gamma may be numerical)" %
                    (len(P.imag), max(P.imag)))
            elif P.nmodes:
                add("OK", "no imaginary phonon modes (%d modes)" % P.nmodes)
        if ibool(incar.get("LEPSILON")) and finished:
            add("OK" if "dielectric" in P.flags else "FAIL", "dielectric tensor %s in OUTCAR" %
                ("present" if "dielectric" in P.flags else "MISSING"))

        if finished:
            exp = {"relax": ["CONTCAR", "vasprun.xml"], "static": ["vasprun.xml"], "dos": ["DOSCAR", "vasprun.xml"],
                   "bands": ["EIGENVAL", "vasprun.xml"], "phonon": ["vasprun.xml"], "md": ["XDATCAR", "vasprun.xml"]}[key]
            if key in NSCF_TYPES and lorbit in (1, 2, 11, 12):
                exp = exp + ["PROCAR"]
            miss_o = [f for f in exp if fsize(job.p(f)) <= 0]
            add("WARN" if miss_o else "OK", ("missing/empty output files: " + ", ".join(miss_o)) if miss_o
                else "expected output files present: " + ", ".join(exp))
            if fsize(job.p("vasprun.xml")) > 0 and "</modeling>" not in tail_text(job.p("vasprun.xml"), 2000):
                add("FAIL", "vasprun.xml is truncated (no closing tag)")
        elif status == "CRASHED" and not fatal_msgs and not ended_bad:
            add("FAIL", "no 'General timing' block at the end of OUTCAR: job did not finish")
        elif status == "STALLED":
            add("WARN", "no OUTCAR/OSZICAR update for %s: hung, killed or waiting on I/O?" % fmt_t(age))

        if done:
            res["E_free"] = last_done["toten"]
            res["E_sigma0"] = last_done.get("e0")
            res["max_force"] = last_done.get("maxf")
        res["pressure"] = P.press
        res["efermi"] = P.efermi
        res["magnetization"] = P.magmom
        eg = P.eig_use
        if eg and eg["vbm"] > -1e8 and eg["cbm"] < 1e8:
            gap = eg["cbm"] - eg["vbm"]
            res["gap"] = max(gap, 0.0)
            res["gap_note"] = "metallic / no gap" if gap <= 0 else "VBM=%.3f CBM=%.3f (occupation-based)" % (eg["vbm"], eg["cbm"])
        lat = None
        cont = parse_poscar(job.p("CONTCAR")) if finished and fsize(job.p("CONTCAR")) > 0 else None
        if cont:
            lat = lat_params(cont["lat"])
        elif P.lat_last:
            lat = lat_params(P.lat_last)
        res["lattice"] = lat
        if lat and P.lat_first:
            res["lattice0"] = lat_params(P.lat_first)
        if finished and int(num(eff("ISPIN"), 1)) == 2 and P.magmom is not None and abs(P.magmom) < 0.01:
            add("INFO", "ISPIN=2 but total magnetization ~ 0 (non-magnetic solution?)")
        if finished and P.efermi is None and key in ("static", "dos", "bands"):
            add("WARN", "no E-fermi found in OUTCAR")

    # ---------------- verdict
    fails = [m for l, m in checks if l == "FAIL"]
    warns = [m for l, m in checks if l == "WARN"]
    if status == "NOT STARTED":
        verdict, vlvl = "NOT STARTED", ("FAIL" if fails else "INFO")
    elif status in ("QUEUED", "STARTING"):
        verdict, vlvl = status, ("FAIL" if fails else "INFO")
    elif status == "CRASHED":
        verdict, vlvl = "CRASHED", "FAIL"
    elif running:
        verdict = status + (" (problems detected)" if fails else "")
        vlvl = "FAIL" if fails else ("WARN" if (warns or status == "STALLED") else "OK")
    else:
        if conv is True and not fails:
            verdict = "FINISHED - CONVERGED"
        elif conv is False:
            verdict = "FINISHED - NOT CONVERGED"
        elif fails:
            verdict = "FINISHED - PROBLEMS"
        else:
            verdict = "FINISHED - OK"
        vlvl = "FAIL" if (fails or conv is False) else ("WARN" if warns else "OK")
        if fails and conv is True:
            verdict = "FINISHED - CONVERGED, but problems"

    return {
        "dir": job.dir, "status": status, "verdict": verdict, "level": vlvl, "type": key, "label": label,
        "incar": incar, "kpoints": kp, "version": P.version, "cores": cores, "ncore": P.ncore, "kpar": P.kpar,
        "functional": pot["funct"] if pot else None,
        "composition": (" ".join("%s%d" % (e, n) for e, n in zip(P.elements, P.ions_per_type))
                        if P.ions_per_type and len(P.elements) >= len(P.ions_per_type) else None),
        "nions": P.nions or (pos["n"] if pos else None), "nkpts": P.nkpts, "nbands": P.nbands, "nelect": P.nelect,
        "ionic_done": len(done), "nsw": nsw, "cur_ionic": P.cur_ionic, "cur_elec": P.cur_elec, "nelm": nelm,
        "start": P.start or tinfo["start"], "elapsed": elapsed, "cpu": P.cpu_total, "maxmem": P.maxmem,
        "avg_ionic_s": avg_ion, "avg_elec_s": avg_el, "eta": eta,
        "last_output_age": age, "results": res, "checks": checks, "targets": (t_f, t_e, ediff),
        "recent": list(P.recent), "steps": [(k, P.steps[k]) for k in done[-10:]],
        "logs": logs["files"], "jobid": logs["jobid"], "sched": sched,
        "timefile": {k: v for k, v in tinfo.items()},
    }


# ============================================================== rendering
class Colors:
    def __init__(self, on):
        self.on = on
        self.map = {"OK": "32", "WARN": "33", "FAIL": "31", "INFO": "36", "dim": "2", "b": "1"}

    def __call__(self, text, lvl):
        return "\033[%sm%s\033[0m" % (self.map[lvl], text) if self.on else text


def short(path, w):
    p = os.path.relpath(path)
    return p if len(p) <= w else ".." + p[-(w - 2):]


def row_of(r):
    res = r["results"]
    prog = "-"
    if r["status"] not in ("NOT STARTED", "QUEUED"):
        if r["type"] in ("relax", "md") and r["nsw"] > 0:
            prog = "%d/%d" % (r["ionic_done"], r["nsw"])
        else:
            prog = "%d" % r["ionic_done"]
    nf = sum(1 for l, _ in r["checks"] if l == "FAIL")
    nw = sum(1 for l, _ in r["checks"] if l == "WARN")
    return [short(r["dir"], 34), r["type"], r["verdict"], fmt_t(r["elapsed"]) if r["elapsed"] is not None else "-",
            prog, fnum(res.get("E_free"), "%.5f", "-"), fnum(res.get("max_force"), "%.3f", "-"),
            fnum(res.get("pressure"), "%.1f", "-"), "%dF/%dW" % (nf, nw)]


def render_table(results, C):
    hdr = ["JOB", "TYPE", "STATUS", "ELAPSED", "IONIC", "E_free(eV)", "maxF", "P(kB)", "ISSUES"]
    rows = [row_of(r) for r in results]
    w = [max(len(hdr[i]), *(len(x[i]) for x in rows)) for i in range(len(hdr))]
    out = ["  ".join(h.ljust(w[i]) for i, h in enumerate(hdr)), "  ".join("-" * x for x in w)]
    for r, x in zip(results, rows):
        cells = [x[i].ljust(w[i]) for i in range(len(hdr))]
        cells[2] = C(cells[2], r["level"])
        out.append("  ".join(cells))
    cnt = {}
    for r in results:
        cnt[r["status"]] = cnt.get(r["status"], 0) + 1
    out.append("")
    out.append("%d job(s): " % len(results) + ", ".join("%d %s" % (v, k.lower()) for k, v in sorted(cnt.items())))
    return out


def render_detail(r, opt, C):
    L = []
    L.append("=" * 79)
    L.append(C("JOB  %s" % short(r["dir"], 70), "b"))
    L.append("=" * 79)
    L.append("Verdict : " + C("[%s] %s" % (r["level"], r["verdict"]), r["level"]))
    L.append("Type    : %s" % r["label"])
    sysl = []
    if r["composition"]:
        sysl.append(r["composition"])
    if r["nions"]:
        sysl.append("%d atoms" % r["nions"])
    if r["nelect"]:
        sysl.append("NELECT=%g" % r["nelect"])
    if r["nkpts"]:
        sysl.append("NKPTS=%d" % r["nkpts"])
    if r["nbands"]:
        sysl.append("NBANDS=%d" % r["nbands"])
    kp = r["kpoints"]
    if kp:
        sysl.append("KPOINTS=%s%s" % (kp["mode"], (" " + "x".join(str(g) for g in kp["grid"])) if kp["grid"] else ""))
    if r["functional"]:
        sysl.append("POTCAR=%s" % r["functional"])
    if sysl:
        L.append("System  : " + "  ".join(sysl))
    par = []
    if r["version"]:
        par.append(r["version"])
    if r["cores"]:
        par.append("%d MPI ranks" % r["cores"])
    if r["ncore"]:
        par.append("band on %d cores" % r["ncore"])
    if r["kpar"]:
        par.append("%d k-groups" % r["kpar"])
    if par:
        L.append("Run     : " + "  ".join(par))
    if r["jobid"] or r["logs"]:
        L.append("Logs    : %s%s" % (", ".join(r["logs"]) or "-", ("   job id %s" % r["jobid"]) if r["jobid"] else ""))

    L.append("\n[INCAR]")
    inc = r["incar"]
    if inc:
        items = ["%s=%s" % (k, inc[k]) for k in INCAR_SHOW if k in inc]
        line = "  "
        for it in items:
            if len(line) + len(it) > 76:
                L.append(line.rstrip())
                line = "  "
            line += it + "   "
        L.append(line.rstrip())
    else:
        L.append("  (INCAR not found)")

    L.append("\n[Timing]")
    if r["start"]:
        L.append("  started          : " + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(r["start"])))
    L.append("  elapsed          : %s%s" % (fmt_t(r["elapsed"]),
             "  (VASP-reported)" if r["status"] == "FINISHED" and r["elapsed"] else ""))
    tf = r["timefile"]
    if tf.get("exists") and tf.get("end"):
        L.append("  time file ended  : " + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(tf["end"])) +
                 ("   exit code %s" % tf["rc"] if tf["rc"] is not None else ""))
    if r["cpu"]:
        L.append("  total CPU time   : %s" % fmt_t(r["cpu"]))
    if r["maxmem"]:
        L.append("  max memory       : %.2f GB" % (r["maxmem"] / 1048576.0))
    if r["avg_ionic_s"]:
        L.append("  per ionic step   : %s (avg of last 5)" % fmt_t(r["avg_ionic_s"]))
    if r["avg_elec_s"]:
        L.append("  per SCF iteration: %s" % fmt_t(r["avg_elec_s"]))
    if r["eta"]:
        L.append("  remaining        : %s (%s)" % r["eta"])
    if r["last_output_age"] is not None and r["status"] != "FINISHED":
        L.append("  last write       : %s ago" % fmt_t(r["last_output_age"]))

    L.append("\n[Progress]")
    L.append("  ionic step %d%s | electronic iteration %d/%d" %
             (max(r["cur_ionic"], 0), ("/%d" % r["nsw"]) if r["nsw"] > 0 else "", r["cur_elec"], r["nelm"]))

    res = r["results"]
    L.append("\n[Results]")
    if "E_free" in res:
        L.append("  free energy TOTEN  : %.8f eV" % res["E_free"])
        if res.get("E_sigma0") is not None:
            L.append("  E(sigma->0)        : %.8f eV" % res["E_sigma0"])
            if r["nions"]:
                L.append("  E(sigma->0)/atom   : %.6f eV" % (res["E_sigma0"] / r["nions"]))
    if res.get("max_force") is not None:
        L.append("  max |F|            : %.5f eV/A" % res["max_force"])
    if res.get("pressure") is not None:
        L.append("  external pressure  : %.2f kB" % res["pressure"])
    if res.get("lattice"):
        a, b, c, al, be, ga, v = res["lattice"]
        L.append("  lattice (a b c)    : %.5f %.5f %.5f A" % (a, b, c))
        L.append("  angles (al be ga)  : %.3f %.3f %.3f deg   V = %.3f A^3" % (al, be, ga, v))
        if res.get("lattice0"):
            a0, b0, c0, _, _, _, v0 = res["lattice0"]
            L.append("  change a b c V     : %+.2f%% %+.2f%% %+.2f%% %+.2f%%" %
                     ((a / a0 - 1) * 100, (b / b0 - 1) * 100, (c / c0 - 1) * 100, (v / v0 - 1) * 100))
    if res.get("efermi") is not None:
        L.append("  E-fermi            : %.4f eV" % res["efermi"])
    if res.get("magnetization") is not None:
        L.append("  total magnetization: %.4f muB" % res["magnetization"])
    if "gap" in res:
        L.append("  gap                : %.4f eV  (%s)" % (res["gap"], res["gap_note"]))

    if r["steps"] and len(r["steps"]) > 1:
        L.append("\n[Last ionic steps]")
        L.append("  %5s %16s %11s %9s %9s %5s %9s" % ("step", "E_free (eV)", "dE (eV)", "maxF", "P(kB)", "SCF", "time"))
        prev = None
        for k, s in r["steps"]:
            dE = (s["toten"] - prev) if prev is not None else None
            prev = s["toten"]
            L.append("  %5d %16.6f %11s %9s %9s %5s %9s" % (
                k, s["toten"], fnum(dE, "%.2e", "-"), fnum(s.get("maxf"), "%.4f", "-"),
                fnum(s.get("press"), "%.2f", "-"), s.get("nelec", "-"), fmt_t(s.get("time")) if s.get("time") else "-"))

    L.append("\n[Checks]")
    order = {"FAIL": 0, "WARN": 1, "INFO": 2, "OK": 3}
    for lvl, msg in sorted(r["checks"], key=lambda x: order[x[0]]):
        L.append("  " + C("[%-4s]" % lvl, lvl) + " " + msg)
    if not r["checks"]:
        L.append("  (nothing to check yet)")

    if r["recent"]:
        L.append("\n[Recent SCF iterations]")
        L.append("  %5s %4s  %10s  %12s  %16s" % ("Ionic", "Elec", "|dE|", "rms(total)", "E_total (eV)"))
        for ion, el, dE, rms, e in r["recent"]:
            L.append("  %5d %4d  %10.2e  %12s  %16.6f" % (ion, el, dE, fnum(rms, "%.2e", "n/a"), e))

    if opt.tail > 0 and os.path.isfile(os.path.join(r["dir"], "OUTCAR")):
        L.append("\n[Last %d lines of OUTCAR]" % opt.tail)
        for ln in tail_text(os.path.join(r["dir"], "OUTCAR"), 20000).splitlines()[-opt.tail:]:
            L.append("  | " + ln.rstrip())
    return L


# ============================================================== export
def export_rows(results):
    rows = []
    for r in results:
        res = r["results"]
        lat = res.get("lattice")
        rows.append({
            "dir": r["dir"], "type": r["type"], "status": r["status"], "verdict": r["verdict"],
            "elapsed_s": r["elapsed"], "ionic_steps_done": r["ionic_done"], "NSW": r["nsw"],
            "E_free_eV": res.get("E_free"), "E_sigma0_eV": res.get("E_sigma0"), "max_force_eV_A": res.get("max_force"),
            "pressure_kB": res.get("pressure"), "efermi_eV": res.get("efermi"), "magnetization": res.get("magnetization"),
            "gap_eV": res.get("gap"), "a": lat[0] if lat else None, "b": lat[1] if lat else None,
            "c": lat[2] if lat else None, "alpha": lat[3] if lat else None, "beta": lat[4] if lat else None,
            "gamma": lat[5] if lat else None, "volume_A3": lat[6] if lat else None,
            "n_fail": sum(1 for l, _ in r["checks"] if l == "FAIL"), "n_warn": sum(1 for l, _ in r["checks"] if l == "WARN"),
            "problems": " | ".join(m for l, m in r["checks"] if l in ("FAIL", "WARN")),
        })
    return rows


def write_exports(results, opt):
    rows = export_rows(results)
    if opt.csv and rows:
        with open(opt.csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    if opt.json:
        slim = []
        for r in results:
            d = dict(r)
            d["checks"] = [{"level": l, "message": m} for l, m in r["checks"]]
            d["eta"] = list(r["eta"]) if r["eta"] else None
            slim.append(d)
        with open(opt.json, "w") as f:
            json.dump(slim, f, indent=1, default=str)


# ============================================================== main
def has_logs(d):
    for g in LOG_GLOBS:
        if glob.glob(os.path.join(d, g)):
            return True
    return False


def discover(paths, opt):
    found = []
    for p in paths:
        if os.path.isfile(p):
            found.append(os.path.dirname(os.path.abspath(p)))
            continue
        for root, dirs, files in os.walk(p):
            dirs[:] = sorted(d for d in dirs if not d.startswith(".") and d != "__pycache__")
            if "OUTCAR" in files:
                found.append(os.path.abspath(root))
            elif "INCAR" in files and "POSCAR" in files and (opt.pending or has_logs(root)):
                found.append(os.path.abspath(root))
    return sorted(set(found))


def clear():
    os.system("cls" if os.name == "nt" else "clear")


def run_once(jobs, opt):
    now = time.time()
    dirs = discover(opt.paths, opt)
    for d in dirs:
        if d not in jobs:
            jobs[d] = Job(d)
    results = []
    for d in dirs:
        j = jobs[d]
        try:
            j.update()
            results.append(analyze(j, now, opt))
        except Exception as e:  # keep monitoring the other jobs
            print("error while analysing %s: %r" % (d, e))
    return results


def main():
    ap = argparse.ArgumentParser(description="Monitor and verify VASP jobs.")
    ap.add_argument("paths", nargs="*", default=["."], help="directories (searched recursively) or OUTCAR files")
    ap.add_argument("-w", "--watch", nargs="?", const=10, type=float, metavar="SEC", help="live refresh (default 10 s)")
    ap.add_argument("-d", "--detail", action="store_true", help="detailed view for every job")
    ap.add_argument("--stall", type=float, default=15, help="minutes without OUTCAR/OSZICAR update before STALLED (default 15)")
    ap.add_argument("--ptol", type=float, default=1.0, help="pressure tolerance in kB for cell relaxations (default 1.0)")
    ap.add_argument("--static-ftol", dest="static_ftol", type=float, default=0.05,
                    help="force (eV/A) above which a static run is flagged as unrelaxed (default 0.05)")
    ap.add_argument("--timefile", default="time.txt", help="job-script time log with 'started at'/'ended at' lines")
    ap.add_argument("--no-scheduler", dest="no_scheduler", action="store_true", help="do not call squeue/sacct/qstat")
    ap.add_argument("--pending", action="store_true", help="also list directories with INCAR+POSCAR but no OUTCAR/log")
    ap.add_argument("--tail", type=int, default=0, help="also show last N lines of OUTCAR")
    ap.add_argument("--csv", help="write summary CSV")
    ap.add_argument("--json", help="write full JSON")
    ap.add_argument("--no-color", action="store_true")
    ap.add_argument("--exit-when-done", action="store_true", help="in watch mode stop when no job is running")
    opt = ap.parse_args()

    try:
        sys.stdout.reconfigure(errors="replace")
    except AttributeError:
        pass
    use_color = sys.stdout.isatty() and not opt.no_color
    if use_color and os.name == "nt":
        os.system("")
    C = Colors(use_color)
    jobs = {}

    while True:
        results = run_once(jobs, opt)
        if opt.watch:
            clear()
        print(C("VASP MONITOR | %s | %d job(s)" % (time.strftime("%Y-%m-%d %H:%M:%S"), len(results)), "b"))
        if not results:
            print("no OUTCAR (or INCAR+POSCAR with logs) found under: " + " ".join(opt.paths))
        elif len(results) == 1 or opt.detail:
            if len(results) > 1:
                print("\n".join(render_table(results, C)))
                print()
            for r in results:
                print("\n".join(render_detail(r, opt, C)))
                print()
        else:
            print()
            print("\n".join(render_table(results, C)))
            for r in results:
                if r["level"] in ("FAIL", "WARN"):
                    print("\n" + C("%s  [%s]" % (short(r["dir"], 60), r["verdict"]), r["level"]))
                    for lvl, msg in r["checks"]:
                        if lvl in ("FAIL", "WARN"):
                            print("   " + C("[%s]" % lvl, lvl) + " " + msg)
            print("\n(use -d for the detailed view of every job)")
        write_exports(results, opt)
        if not opt.watch:
            break
        if opt.exit_when_done and results and not any(r["status"] in ("RUNNING", "STALLED", "QUEUED", "STARTING")
                                                       for r in results):
            break
        try:
            time.sleep(opt.watch)
        except KeyboardInterrupt:
            print("\nMonitoring stopped.")
            break


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        print("\nMonitoring stopped.")
    except BrokenPipeError:      # e.g. output piped into head
        try:
            sys.stdout.close()
        except Exception:
            pass
