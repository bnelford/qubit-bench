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
P0, P1 = [[1, 0], [0, 0]], [[0, 0], [0, 1]]


# --- Independent simulator -------------------------------------------------

def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def on_qubits(n, ops):
    """Kronecker product over q0..q(n-1), identity where no gate is given."""
    return functools.reduce(kron, [ops.get(q, GATES["I"]) for q in range(n)])


def operator(n, gate, target, control=None):
    if gate != "CX":
        return on_qubits(n, {target: GATES[gate]})
    off = on_qubits(n, {control: P0})
    on = on_qubits(n, {control: P1, target: GATES["X"]})
    return [[x + y for x, y in zip(r, s)] for r, s in zip(off, on)]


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
    rng = random.Random(2026)
    for _ in range(60):
        n = rng.choice((1, 2, 3))
        steps = []
        for _ in range(rng.randint(1, 10)):
            if n > 1 and rng.random() < 0.3:
                steps.append(("CX", *rng.sample(range(n), 2)))
            else:
                steps.append((rng.choice("IXYZHST"), rng.randrange(n)))
        circuits.append({"n": n, "steps": steps})
    return circuits


class QubitBench(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.circuits = make_circuits()
        cls.r = run_in_browser({"circuits": cls.circuits})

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
        self.assertEqual(self.r["layout"], {"360": [], "390": [], "768": []})


if __name__ == "__main__":
    unittest.main()
