# Qubit Bench

[![Tests](https://github.com/bnelford/qubit-bench/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/bnelford/qubit-bench/actions/workflows/tests.yml)
[![Live site](https://img.shields.io/website?url=https%3A%2F%2Fbnelford.github.io%2Fqubit-bench%2F&label=live%20site)](https://bnelford.github.io/qubit-bench/)
[![License: MIT](https://img.shields.io/github/license/bnelford/qubit-bench)](LICENSE)

An interactive bench for learning how quantum gates work. Build a circuit on one to three qubits, step through it, and see the matrix multiplying the state vector at every step.

**Try it: https://bnelford.github.io/qubit-bench/**

## What it does

- Builds circuits from the I, X, Y, Z, H, S and T gates plus CNOT and Toffoli
- Shows the gate matrix, the state vector before and after, and (for two or three qubits) the full operator matrix
- Draws a Bloch sphere per qubit; the arrow shrinks when a qubit is entangled
- Samples 1,024 simulated measurement shots
- Includes presets: HZH = X, a Bell pair, a GHZ state, a Toffoli AND table, and Deutsch's algorithm with constant and balanced oracles
- Has a reference card for every gate

Two explainer pages come with hands-on labs:

- [Bits vs qubits](https://bnelford.github.io/qubit-bench/gates.html): how quantum gates compare with classical logic gates. Labs cover reversibility, interference and copying.
- [Qubits together](https://bnelford.github.io/qubit-bench/together.html): why groups of qubits can do things groups of bits can't, and where the limits are. Labs cover scaling, the CHSH game and Grover's search.

## Controls

| Input | Action |
| --- | --- |
| `I` `X` `Y` `Z` `H` `S` `T` | Add that gate on the target qubit |
| `C` | Add a CNOT |
| `F` | Add a Toffoli (three qubits; the two that aren't the target are the controls) |
| `←` `→` | Step backward or forward |
| `Backspace` | Delete the current step |
| Click a circuit column | Jump to that step |

Kets read q0 q1 q2 from left to right, so q0 is the most significant bit. Some other tools, including Qiskit, use the opposite order.

## Run it locally

Download the repo and open `index.html` in a browser. There is no build step and there are no JavaScript dependencies. The fonts are included, so it works offline.

Links such as `index.html#preset=bell` open a preset circuit.

Your circuit is saved in the browser's local storage. The app does not send it anywhere.

## How it works

Each page is a plain HTML file. They share `quantum.js`, the simulator, and `style.css`. The simulator is an ideal state-vector model: exact gates, no noise, and all qubits starting in |0⟩.

GitHub Pages serves the root of the `main` branch, so a push to `main` updates the site.

## Tests

The tests open the page in headless Chrome, build circuits by clicking the controls, and compare what the page shows with a separate simulator written in Python. They check every lab on the explainer pages against separate calculations too, and cover the presets, keyboard shortcuts, saved circuits, bundled fonts and narrow screens.

With Python 3.9 or later and Chrome installed, run this from the repo root:

```bash
python3 -m unittest discover -s tests -v
```

GitHub Actions runs the same command on every pull request and every push to `main`.

## License

The code is under the [MIT license](LICENSE). The Inter and Inter Tight fonts are under the SIL Open Font License 1.1: see [OFL-Inter.txt](fonts/OFL-Inter.txt) and [OFL-InterTight.txt](fonts/OFL-InterTight.txt).
