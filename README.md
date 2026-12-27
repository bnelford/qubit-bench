# Qubit Bench

An interactive bench for learning how quantum gates work. Build a circuit on one to three qubits, step through it, and see the matrix multiplying the state vector at every step.

**Try it: https://bnelford.github.io/qubit-bench/**

## What it does

- Builds circuits from the I, X, Y, Z, H, S and T gates plus CNOT
- Shows the gate matrix, the state vector before and after, and (for two or three qubits) the full operator matrix
- Draws a Bloch sphere per qubit; the arrow shrinks when a qubit is entangled
- Samples 1,024 simulated measurement shots
- Includes presets: HZH = X, a Bell pair, a GHZ state, and Deutsch's algorithm with constant and balanced oracles
- Has a reference card for every gate

## Controls

| Input | Action |
| --- | --- |
| `I` `X` `Y` `Z` `H` `S` `T` | Add that gate on the target qubit |
| `C` | Add a CNOT |
| `←` `→` | Step backward or forward |
| `Backspace` | Delete the current step |
| Click a circuit column | Jump to that step |

Kets read q0 q1 q2 from left to right, so q0 is the most significant bit. Some other tools, including Qiskit, use the opposite order.

## Run it locally

Download the repo and open `index.html` in a browser. There is no build step and there are no JavaScript dependencies. The page loads the Inter and Inter Tight fonts from Google Fonts and falls back to system fonts offline.

Your circuit is saved in the browser's local storage. The app does not send it anywhere.

## How it works

Everything is in `index.html`. It is an ideal state-vector simulator: exact gates, no noise, and all qubits starting in |0⟩.

GitHub Pages serves the root of the `main` branch, so a push to `main` updates the site.

## License

[MIT](LICENSE)
