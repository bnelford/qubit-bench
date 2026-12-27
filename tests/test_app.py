"""Browser tests for Qubit Bench. Needs Python 3.9+ and Chrome or Chromium.

Run from the repo root:  python3 -m unittest discover -s tests -v
Set CHROME to the browser's path if it is not found automatically.

The expected results come from the small simulator below. It shares no code with
the app: it multiplies full operators built with Kronecker products, while the
app updates pairs of amplitudes in place.
"""
import cmath
import functools
import http.server
import json
import math
import os
import pathlib
import random
import re
import shutil
import subprocess
import tempfile
import threading
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
R = 1 / math.sqrt(2)
GATES = {
    "I": [[1, 0], [0, 1]],
    "X": [[0, 1], [1, 0]],
    "Y": [[0, -1j], [1j, 0]],
    "Z": [[1, 0], [0, -1]],
    "H": [[R, R], [R, -R]],
    "S": [[1, 0], [0, 1j]],
    "T": [[1, 0], [0, cmath.exp(1j * math.pi / 4)]],
}
P1 = [[0, 0], [0, 1]]


# --- Independent simulator -------------------------------------------------

def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def on_qubits(n, ops):
    """Kronecker product over q0..q(n-1), identity where no gate is given."""
    return functools.reduce(kron, [ops.get(q, GATES["I"]) for q in range(n)])


def operator(n, gate, target, *controls):
    if not controls:
        return on_qubits(n, {target: GATES[gate]})
    # Identity, with the part where every control is 1 swapped for X on the target.
    fires = {c: P1 for c in controls}
    parts = zip(on_qubits(n, {}), on_qubits(n, fires), on_qubits(n, {**fires, target: GATES["X"]}))
    return [[i - p + x for i, p, x in zip(*rows)] for rows in parts]


def matvec(m, v):
    return [sum(x * y for x, y in zip(row, v)) for row in m]


def simulate(n, steps):
    v = [1] + [0] * (2 ** n - 1)
    for s in steps:
        v = matvec(operator(n, *s), v)
    return v


def bloch(n, v, q):
    """Expectation values of X, Y and Z on one qubit."""
    out = []
    for g in "XYZ":
        w = matvec(on_qubits(n, {q: GATES[g]}), v)
        out.append(sum(complex(a).conjugate() * b for a, b in zip(v, w)).real)
    return out


# --- Reading the page ------------------------------------------------------

EXACT = {"0": 0, "1": 1, "1/√2": R, "1/2": 0.5, "1/(2√2)": R / 2, "1/4": 0.25}


def parse(text):
    """Turn displayed text such as '1/2 − i/√2' into a complex number."""
    text = text.replace(" ", "").replace("−", "-")
    total = 0
    for sign, term in re.findall(r"([+-]?)([^+-]+)", text):
        unit = 1
        if "i" in term:
            unit = 1j
            term = term.replace("i", "1") if term.startswith("i") else term.replace("i", "")
        value = EXACT[term] if term in EXACT else float(term)
        total += (-1 if sign == "-" else 1) * value * unit
    return total


def find_chrome():
    names = ["google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome"]
    mac = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
    found = os.environ.get("CHROME") or next(filter(None, map(shutil.which, names)), None)
    if not found and os.path.exists(mac):
        found = mac
    if not found:
        raise RuntimeError("Chrome not found; set the CHROME environment variable")
    return found


def run_in_browser(cases, timeout=45):
    done, box = threading.Event(), {}

    class Handler(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a, **k):
            super().__init__(*a, directory=str(ROOT), **k)

        def log_message(self, *a):
            pass

        def do_GET(self):
            if self.path != "/cases":
                return super().do_GET()
            body = json.dumps(cases).encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            box["results"] = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            self.send_response(204)
            self.end_headers()
            done.set()

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    tmp = tempfile.mkdtemp(prefix="qubit-bench-")
    with open(os.path.join(tmp, "chrome.log"), "w+") as log:
        proc = subprocess.Popen(
            [find_chrome(), "--headless=new", "--disable-gpu", "--no-first-run",
             "--force-prefers-reduced-motion", "--disable-background-networking",
             "--remote-debugging-port=0", f"--user-data-dir={tmp}/profile",
             f"http://127.0.0.1:{server.server_port}/tests/harness.html"],
            stdout=log, stderr=log)
        try:
            if not done.wait(timeout):
                log.seek(0)
                raise RuntimeError("No result from the browser.\n" + log.read()[-3000:])
        finally:
            proc.terminate()
            try:
                proc.wait(10)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.wait()
            server.shutdown()
            server.server_close()
            shutil.rmtree(tmp, ignore_errors=True)
    if "crash" in box["results"]:
        raise RuntimeError("Harness failed: " + box["results"]["crash"])
    return box["results"]


def make_circuits():
    """Every gate on every qubit, then seeded random circuits."""
    circuits = []
    for n in (1, 2, 3):
        prep = [(g, q) for q in range(n) for g in "HT"]
        for t in range(n):
            circuits += [{"n": n, "steps": prep + [(g, t)]} for g in GATES]
            circuits += [{"n": n, "steps": prep + [("CX", t, c)]} for c in range(n) if c != t]
        if n == 3:
            circuits += [{"n": 3, "steps": prep + [("CCX", t, *{0, 1, 2} - {t})]} for t in range(3)]
    rng = random.Random(2026)
    for _ in range(60):
        n = rng.choice((1, 2, 3))
        steps = []
        for _ in range(rng.randint(1, 10)):
            if n == 3 and rng.random() < 0.2:
                steps.append(("CCX", *rng.sample(range(3), 3)))
            elif n > 1 and rng.random() < 0.3:
                steps.append(("CX", *rng.sample(range(n), 2)))
            else:
                steps.append((rng.choice("IXYZHST"), rng.randrange(n)))
        circuits.append({"n": n, "steps": steps})
    return circuits


class QubitBench(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.circuits = make_circuits()
        rng = random.Random(7)
        cls.angles = [[7.5 * rng.randint(-12, 12) for _ in range(4)] for _ in range(20)]
        cls.r = run_in_browser({"circuits": cls.circuits, "angles": cls.angles})

    def assertVector(self, shown, expected):
        self.assertEqual(len(shown), len(expected))
        for text, want in zip(shown, expected):
            self.assertAlmostEqual(abs(parse(text) - want), 0, delta=0.001, msg=f"{text} != {want}")

    def each_circuit(self, check):
        self.assertEqual(len(self.r["circuits"]), len(self.circuits))
        for c, seen in zip(self.circuits, self.r["circuits"]):
            with self.subTest(**c):
                check(c["n"], c["steps"], seen)

    def test_no_script_errors(self):
        self.assertEqual(self.r["errors"], [])

    def test_state_vectors(self):
        def check(n, steps, seen):
            v = simulate(n, steps)
            self.assertEqual(seen["step"], f"Step {len(steps)} of {len(steps)}")
            self.assertEqual(seen["kets"], [f"|{i:0{n}b}⟩" for i in range(2 ** n)])
            self.assertVector(seen["amps"], v)
            for shown, a in zip(seen["percent"], v):
                self.assertAlmostEqual(float(shown), 100 * abs(a) ** 2, delta=0.051)

        self.each_circuit(check)

    def test_bloch_vectors(self):
        def check(n, steps, seen):
            v = simulate(n, steps)
            self.assertEqual(len(seen["bloch"]), n)
            for q, text in enumerate(seen["bloch"]):
                want = bloch(n, v, q)
                shown = [float(x) for x in re.search(r"\((.*?)\)", text).group(1).split(",")]
                for a, b in zip(shown, want):
                    self.assertAlmostEqual(a, b, delta=0.0051)
                self.assertEqual("entangled" in text, math.hypot(*want) < 0.98)

        self.each_circuit(check)

    def test_full_matrices(self):
        def check(n, steps, seen):
            if n > 1:
                self.assertVector(seen["matrix"], sum(operator(n, *steps[-1]), []))

        self.each_circuit(check)

    def test_presets(self):
        want = {
            "hzh": [0, 1], "sup": [R, R], "hh": [1, 0], "tttt": [0, 1], "ys": [0, 1j],
            "bell": [R, 0, 0, R], "ghz": [R, 0, 0, 0, 0, 0, 0, R],
            "tof": [0.5, 0, 0.5, 0, 0.5, 0, 0, 0.5],
            "dc": [R, -R, 0, 0], "db": [0, 0, R, -R],
        }
        self.assertEqual(set(self.r["presets"]), set(want))
        for name, v in want.items():
            with self.subTest(preset=name):
                self.assertVector(self.r["presets"][name]["amps"], v)

    def test_measurement(self):
        a, b, c, d = self.r["shots"]
        self.assertEqual((a + b + c + d, b, c), (1024, 0, 0))
        # Eight standard deviations: a false alarm is about a one in 10^15 event.
        self.assertAlmostEqual(a, 512, delta=128)

    def test_controls(self):
        self.assertEqual(self.r["first"], "Step 2 of 3")
        self.assertEqual(self.r["ui"], {
            "prev": "Step 1 of 2", "next": "Step 2 of 2", "del": "Step 1 of 1",
            "undo": "Step 2 of 2", "clear": "Step 0 of 0", "undoClear": "Step 2 of 2",
            "column": "Step 1 of 2", "cnotDisabledOnSameQubit": True,
            "keys": "IXYZHST", "left": "Step 6 of 7", "right": "Step 7 of 7",
            "backspace": "Step 6 of 6", "cnotKey": "Step 1: CNOT, control q0, target q1",
            "toffoliOnTwo": [True, "Step 1 of 1"],
            "toffoliKey": "Step 1: Toffoli, controls q0 and q2, target q1",
            "toffoliReload": True, "toffoliDropped": "Step 0 of 0",
        })

    def test_circuit_survives_reload(self):
        self.assertTrue(self.r["persisted"])

    def test_fonts_are_bundled(self):
        self.assertEqual(self.r["fonts"], [["loaded"]] * 4)

    def test_no_external_requests(self):
        self.assertTrue(self.r["resources"])
        for url in self.r["resources"]:
            self.assertTrue(url.startswith(self.r["origin"] + "/"), url)

    def test_fits_narrow_screens(self):
        self.assertEqual(len(self.r["layout"]), 9)
        for size, overflowing in self.r["layout"].items():
            self.assertEqual(overflowing, [], size)

    # --- Links between pages

    def test_preset_links(self):
        for name, seen in self.r["links"].items():
            self.assertEqual(seen, self.r["presets"][name], name)
        self.assertEqual(self.r["linkEditsKept"], "Step 0 of 0")
        self.assertEqual(self.r["linkUndo"], "Step 3 of 3 8")
        self.assertEqual(self.r["badLink"], "Step 3 of 3")

    def test_local_links_resolve(self):
        for page in ROOT.glob("*.html"):
            for link in re.findall(r'(?:href|src)="([^"]+)"', page.read_text(encoding="utf-8")):
                path, _, tag = link.partition("#")
                self.assertTrue((ROOT / path).is_file(), f"{page.name}: {link}")
                if tag:
                    self.assertIn(tag.replace("preset=", ""), self.r["presets"], page.name)

    # --- gates.html

    def test_reversible_logic_lab(self):
        logic = {"AND": lambda a, b: a & b, "OR": lambda a, b: a | b, "NAND": lambda a, b: 1 - (a & b),
                 "XOR": lambda a, b: a ^ b, "NOT": lambda a, b: 1 - a}
        seen = set()
        for row in self.r["gates"]["logic"]:
            g, a, b = row["g"], row["a"], row["b"]
            seen.add((g, a, b))
            f = logic[g](a, b)
            start, end = {"NOT": (f"{a}", f"{f}"), "XOR": (f"{a}{b}", f"{a}{f}")}.get(
                g, (f"{a}{b}0", f"{a}{b}{f}"))
            with self.subTest(gate=g, a=a, b=b):
                self.assertEqual(row["classical"], f"{a if g == 'NOT' else f'{a}{b}'} → {f}")
                self.assertEqual(row["quantum"], f"|{start}⟩ → |{end}⟩")
                self.assertTrue(row["detail"].endswith(f"Backwards: |{end}⟩ → |{start}⟩."))
                same = sum(logic[g](x, y) == f for x in (0, 1) for y in (0, 1))
                self.assertEqual("can't be undone" in row["verdict"], g != "NOT" and same > 1)
        self.assertEqual(len(seen), 20)

    def test_coin_lab(self):
        even = ["50%", "50%"]
        sure = ["100%", "0%"]
        self.assertEqual(self.r["gates"]["flips"],
                         [[sure, sure], [even, even], [even, sure], [even, even], [even, sure]])

    def test_copy_lab(self):
        c = self.r["gates"]["copies"]
        zero, one = ["100%", "0%", "0%", "0%"], ["0%", "0%", "0%", "100%"]
        self.assertEqual(c["|0⟩"][:2], [zero, zero])
        self.assertEqual(c["|1⟩"][:2], [one, one])
        self.assertEqual(c["|+⟩"][:2], [["50%", "0%", "0%", "50%"], ["25%"] * 4])
        self.assertEqual([c[k][2].startswith("Not a copy") for k in ("|0⟩", "|1⟩", "|+⟩")], [False, False, True])

    # --- together.html

    def test_size_lab(self):
        for n, size in (("1", "32 bytes"), ("10", "16 KiB"), ("30", "16 GiB"), ("60", "16 EiB")):
            digits, amps, note = self.r["together"]["size"][n]
            self.assertEqual(digits.split()[0], n)
            self.assertEqual(amps, f"{2 ** int(n):,} amplitudes")
            self.assertIn(f"takes {size} at", note)

    def test_bell_game_with_bits(self):
        rates = []
        for row in self.r["together"]["plans"]:
            a0, a1, b0, b1 = (row["p"] >> i & 1 for i in range(4))
            wins = [a0 == b0, a0 == b1, a1 == b0, a1 != b1]
            self.assertEqual(row["cases"], ["Win" if w else "Lose" for w in wins])
            self.assertEqual(row["rate"], f"{25 * sum(wins)}%")
            rates.append(sum(wins))
        self.assertEqual((len(rates), max(rates)), (16, 3))

    def test_bell_game_with_qubits(self):
        # Halves of a Bell pair measured at angles a and b agree with probability cos²(a − b).
        for (a0, a1, b0, b1), row in zip(self.angles, self.r["together"]["angles"]):
            agree = [math.cos(math.radians(a - b)) ** 2 for a, b in ((a0, b0), (a0, b1), (a1, b0), (a1, b1))]
            win = agree[:3] + [1 - agree[3]]
            for shown, want in zip(row["cases"] + [row["rate"]], win + [sum(win) / 4]):
                self.assertAlmostEqual(float(shown.rstrip("%")), 100 * want, delta=0.051)
        self.assertEqual(self.r["together"]["best"], "85.4%")
        bits, qubits = map(int, re.findall(r"won (\d+)", self.r["together"]["played"]))
        self.assertTrue(0 <= bits <= 1000)
        self.assertAlmostEqual(qubits, 853.6, delta=90)  # eight standard deviations

    def test_grover_lab(self):
        reflect = [[2 / 8 - (i == j) for j in range(8)] for i in range(8)]
        for mark, moves in self.r["together"]["grover"].items():
            v = [1 / math.sqrt(8)] * 8
            check = [[(i == j) * (-1 if i == int(mark) else 1) for j in range(8)] for i in range(8)]
            for move, row in enumerate(moves):
                for shown, pct, a in zip(row["amps"], row["percent"], v):
                    self.assertAlmostEqual(float(shown.replace("−", "-")), a, delta=0.0051)
                    self.assertAlmostEqual(float(pct.rstrip("%")), 100 * a * a, delta=0.051)
                checks = (move + 1) // 2
                self.assertEqual(row["chance"][0], row["percent"][int(mark)])
                self.assertAlmostEqual(float(row["chance"][1].rstrip("%")), 12.5 * (checks + 1), delta=0.051)
                v = matvec(reflect if move % 2 else check, v)


if __name__ == "__main__":
    unittest.main()
