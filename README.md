# FX Correlator — RTL-to-GDS Implementation

**EE 671: VLSI Design | Course Project 2 | Team 10**

An FPGA/ASIC-oriented digital design project implementing an **FX correlator** for multi-antenna signal processing. The design combines frequency-domain processing using pipelined FFT engines with cross-correlation and auto-correlation to analyze signals across multiple antenna channels.

The project covers MATLAB reference modeling, Verilog RTL design, simulation, logic synthesis, physical design, and physical verification.

## Overview

An FX correlator transforms sampled antenna signals into the frequency domain, then computes correlations between antenna pairs across frequency bins. This architecture is commonly used in radio astronomy and multi-channel signal-processing systems.

The design is based on four input antenna streams and a 64-point pipelined Radix-2 Decimation-in-Frequency (DIF) FFT using a Radix-2 Single-Path Delay Feedback (R2SDF) architecture.

### Key Specifications

| Parameter | Specification |
|---|---|
| Number of antenna inputs | 4 |
| Input data width | 8-bit signed I/Q components |
| FFT size | 64 points |
| FFT architecture | 6-stage pipelined Radix-2 DIF R2SDF |
| Twiddle-factor width | 10 bits |
| FFT output width | 16 bits |
| Cross-correlation pairs | 6 |
| Auto-correlation channels | 4 |
| Integration length | 256 FFT spectra |
| Target clock frequency | 250 MHz |
| Implementation scope | RTL, synthesis, physical design, and verification |

## Architecture

The processing flow consists of the following stages:

1. **Input sampling:** Accepts packed real and imaginary input samples from four antenna channels.
2. **Frequency transformation:** Processes the antenna streams using 64-point pipelined FFT engines.
3. **Correlation computation:** Computes six cross-correlation products between distinct antenna pairs and four auto-correlation products.
4. **Accumulation:** Integrates correlation products across 256 FFT spectra.
5. **Output readout:** Provides correlation data along with frequency-bin, output-word, and validity information.

## Repository Structure

```text
FX_Correlator/
├── Group_10_Report.pdf
├── MATLAB/
│   ├── compare_pnr.m
│   ├── fx_correlator_ref.m
│   └── gen_vectors.m
├── Physical_Design/
│   ├── Reports/
│   │   ├── area.rpt
│   │   ├── power.rpt
│   │   ├── fx_correlator_top_postRoute.summary
│   │   └── timingReports/
│   └── RTL/
│       ├── fx_correlator_top_soc.v
│       ├── hex_files/
│       └── wave_pnr.vcd
├── Physical_Verification/
│   ├── Conn_regular.rpt
│   ├── Conn_special.rpt
│   ├── fx_correlator_top.antenna.rpt
│   └── fx_correlator_top.geom.rpt
├── Synthesis/
│   ├── Logs/
│   └── RTL/
├── Verilog/
│   ├── fft64_r2sdf.v
│   ├── fx_correlator_top.v
│   ├── fx_correlator_top_TB.v
│   ├── r2sdf_stage.v
│   ├── twiddle_rom.v
│   ├── hex_files/
│   └── wave.vcd
├── README.md
└── ...
```

## Tools and Implementation Flow

- **MATLAB:** Reference modeling, test-vector generation, and comparison of implementation results.
- **Icarus Verilog:** RTL simulation.
- **GTKWave:** Waveform inspection.
- **Cadence Genus:** Logic synthesis and synthesis reporting.
- **Cadence Innovus:** Physical design and place-and-route.
- **Cadence Incisive:** Post-synthesis and post-layout simulation, as documented in the project flow.

The repository contains RTL source files, testbenches, hexadecimal test vectors, simulation waveforms, synthesis reports, physical-design reports, physical-verification reports, and the complete course-project report.

## Verification and Reports

The project includes resources for examining the design at multiple stages:

- RTL simulation waveforms and reference test vectors.
- MATLAB reference-model and comparison scripts.
- Synthesis area, power, and timing reports.
- Post-clock-tree-synthesis and post-route timing reports.
- Physical-verification reports covering connectivity, antenna checks, and geometry.

The reports can be used to study the relationship between RTL design, synthesized hardware, timing closure, and physical implementation.

## Getting Started

Clone the repository:

```bash
git clone https://github.com/userofmeet/FX_Correlator.git
cd FX_Correlator
```

Inspect the Verilog RTL and testbench in `Verilog/`, and the reference-model and comparison scripts in `MATLAB/`.

Simulation and implementation commands depend on the installed EDA tools and the relevant project configuration. Refer to the source files and `Group_10_Report.pdf` for the documented methodology and design details.

## Project Team

**Team 10 — EE 671: VLSI Design**

- Meet Jain
- Rajas Tatwawadi
- Abhineet Singh
- Uday Gupta

## Acknowledgment

Course project completed as part of EE 671: VLSI Design.

---

*This repository is intended for educational and research purposes in digital VLSI design, FFT architectures, signal processing, and RTL-to-GDS implementation.*
