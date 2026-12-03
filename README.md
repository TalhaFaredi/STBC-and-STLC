# Signal Atlas

Signal Atlas is an offline wireless communications lab for learning space–time block coding (STBC), space–time line coding (STLC), and transmit diversity. It combines ten animated lessons, a browser-based bit error rate (BER) simulator, and reproducible research downloads.

## Run locally

Install Python 3 and use a modern browser with Canvas 2D and Web Worker support. No Python packages, JavaScript build tools, or sign-in are required.

1. Clone this repository and open a terminal in its root. If you downloaded a ZIP, extract the entire archive first.
2. On Windows, run `py Start_Signal_Atlas.py`. On macOS or Linux, run `python3 Start_Signal_Atlas.py`.
3. The launcher starts a local HTTP server and opens the browser. If the browser does not open, copy the address printed in the terminal.
4. Leave the terminal open while using the lab. Press <kbd>Ctrl</kbd> + <kbd>C</kbd> to stop the server.

The lessons, simulator, tables, and bundled downloads work offline. The DOI links in Research require internet access.

## Screenshots

### Wireless channel

The opening lesson follows a signal along direct and reflected paths from a base station to a phone.

![Wireless channel lesson showing a city street, signal paths, and experiment controls](docs/screenshots/wireless-channel.png)

### Alamouti STBC

This lesson shows how two symbols are arranged across two transmit antennas and two time slots.

![Alamouti STBC lesson showing the two-slot transmit grid](docs/screenshots/alamouti-stbc.png)

### Space–time line code

This lesson illustrates how transmitter-side channel knowledge simplifies the receiver's symbol recovery.

![STLC lesson showing two receive ports and the symbol recovery calculation](docs/screenshots/space-time-line-code.png)

### BER lab

The default coherent run compares STBC, STLC, and graph beam selection over six SNR values. With 1,024 packets of 32 bits each, the simulator measures 32,768 information bits per scheme at each SNR.

![Completed BER simulation showing the three curves and error counts](docs/screenshots/ber-lab.png)

### Graph code audit

The research view shows how swapping 19 bit placements changes which antenna pairs carry a codeword difference.

![Research view showing the 19-swap graph code audit and rank calculation](docs/screenshots/graph-code-audit.png)

## Code map

| File | Responsibility |
| --- | --- |
| [`Start_Signal_Atlas.py`](Start_Signal_Atlas.py) | Serves the project directory on an available loopback port using Python's standard library and opens the browser. |
| [`index.html`](index.html) | Defines the page shell, workspace navigation, learning path, and glossary dialog. It loads the lesson definitions and datasets before the UI scripts. |
| [`style.css`](style.css) | Styles the responsive layout, navigation, cards, controls, and tables. |
| [`app.js`](app.js) | Routes URL fragments, renders lessons, handles animation and quiz controls, and saves lesson completion in browser local storage for the current origin. |
| [`lessons.js`](lessons.js) | Defines the ten lessons, computes example signal values, and draws interactive Canvas diagrams. It exposes the lesson definitions as `window.RadioLessons`. |
| [`experiments.js`](experiments.js) | Reads lab settings, manages the simulation worker, plots BER on a logarithmic axis, exports CSV, and renders the research panels. |
| [`radio-worker.js`](radio-worker.js) | Validates experiment settings and runs the seeded Monte Carlo model for each SNR point, off the UI thread. |
| [`data.js`](data.js) | Exposes the bundled research data as `window.LabData`, including benchmark, beamforming, graph repair, and swap results. |
| [`assets/`](assets/) | Contains the street illustration, methods PDF, MATLAB example, and experiment archives. |

## How the BER simulator works

1. In **BER lab**, select an experiment, antenna configuration, fading model, SNR sweep, packet count, payload size, and random seed. Select **Run simulation**.
2. The interface sends those settings to `radio-worker.js`. The worker validates them and initializes a repeatable random sequence for each SNR and antenna configuration. Within each point, competing schemes share payload bits, physical fading draws, and data noise.
3. In the trained-channel experiment, the worker compares STBC, STLC, and graph beam selection. Each scheme uses the same total pilot budget with a different forward and reverse allocation. The differential experiment compares differential STLC with pilot-assisted maximum-ratio combining (MRC) and uses a two-slot reference block.
4. The worker sends a `point` message for every completed SNR and a `done` message with the run summary. BER is the number of incorrect information-bit decisions divided by the number sent. A hollow triangle marks the conservative 95% upper bound when a scheme records zero errors. **Download CSV** exports one row per scheme and SNR with the settings, counts, BER, and interval bounds.

The **Research** workspace loads precomputed results from `data.js`. Use the **Array comparisons** filters to inspect those results or **Code & papers** to open the methods and experiment downloads.

## Reproduce the research experiments

| Download | Contents |
| --- | --- |
| [Graph Code Audit](assets/Graph_Code_Audit.zip) | Python graph rank and repair code, a rank witness, paired beam checks, and the paired BER results. Extract the archive and follow its README. |
| [Space-Time Simulation](assets/Space_Time_Simulation.zip) | Python waveform models, verification checks, benchmark scripts, figures, and CSV results. Extract the archive and follow its README and dependency instructions. |
| [Space-Time Code Study](assets/Space_Time_Code_Study.pdf) | Mathematical methods for the encoders, detectors, and energy accounting. |
| [MATLAB 2×2 example](assets/demo_2x2.m) | A runnable example that steps through a two-transmit, two-receive system. |
