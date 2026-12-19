[![DOI](https://zenodo.org/badge/github/1479654853.svg)](https://doi.org/10.5281/zenodo.25427847)
# Kirchhoff-TE: Energetic Traffic Engineering for 3-Tier Clos Fabrics

A lightweight Go prototype of an SDN traffic engineering optimizer (WCMP / Packet Spraying) for 3-tier data center switching fabrics (**Clos / Fat-Tree**, **RoCEv2**), based on **Thomson's principle** and **generalized Kirchhoff's laws**.

## Overview

Instead of combinatorial shortest-path searches, each network link is modeled as a non-linear conductance proportional to its residual queue sensitivity under the M/M/1 Kleinrock delay metric (accounting for background cross-traffic $f_i^{\text{bg}}$):

$$G_i = \frac{|f_i|}{\partial D / \partial f_i} = \frac{|f_i| \cdot (C_i - f_i - f_i^{\text{bg}})^2}{C_i}$$

At each iteration, optimal flow proportions are obtained by solving the weighted graph Laplacian system:

$$(A \cdot \text{diag}(G) \cdot A^T) \cdot U = I_{\text{ext}}$$

The algorithm guarantees strict descent for any smooth convex delay function and converges **50x+ faster** than classical Frank–Wolfe routing while maintaining exact flow conservation at every node.

## Test Topology (`BuildClosAnycast`)

14-node 3-tier Clos fabric (`Edge` — `Aggregation` — `Core`) with background cross-traffic (`30–55 Gbps`) on four core/aggregation links. Three compute racks (`190 Gbps` total) stream checkpoints to two interchangeable storage receivers (`Anycast` via virtual ground `Sink 13`):

```mermaid
flowchart LR
    classDef core fill:#f3e5f5,stroke:#6a1b9a,stroke-width:2px,color:#4a148c,font-weight:bold;
    classDef agg fill:#e1f5fe,stroke:#0277bd,stroke-width:1.5px,color:#01579b;
    classDef src fill:#e8f5e9,stroke:#2e7d32,stroke-width:2px,color:#1b5e20,font-weight:bold;
    classDef dst fill:#fff3e0,stroke:#ef6c00,stroke-width:2px,color:#e65100,font-weight:bold;
    classDef gnd fill:#eceff1,stroke:#455a64,stroke-width:2px,color:#263238,font-weight:bold;
    classDef bg fill:#ffebee,stroke:#c62828,stroke-width:1.5px,stroke-dasharray: 4 4,color:#b71c1c,font-weight:bold;

    %% Tier 1: Compute Sources
    E0["Edge 0 (+80G)"]:::src
    E1["Edge 1 (+70G)"]:::src
    E2["Edge 2 (+40G)"]:::src

    %% Tier 2: Agg In
    A3["Agg 3"]:::agg
    A4["Agg 4"]:::agg

    %% Tier 3: Core
    C5["Core 5"]:::core
    C6["Core 6"]:::core
    C7["Core 7"]:::core
    C8["Core 8"]:::core

    %% Tier 2: Agg Out
    A9["Agg 9"]:::agg
    A10["Agg 10"]:::agg

    %% Tier 1: Storage Receivers
    E11["Edge 11 (Receiver 1)"]:::dst
    E12["Edge 12 (Receiver 2)"]:::dst

    %% Virtual Ground
    GND(["Sink 13 (Ground -190G)"]):::gnd

    %% Background Cross-Traffic Source
    BG["Background Traffic<br/>(Neighboring Racks)"]:::bg

    %% Standard Fabric Links
    E0 --> A3 & A4
    E1 --> A3 & A4
    E2 --> A3 & A4

    A3 --> C5 & C6 & C7 & C8
    A4 --> C5 & C6 & C7 & C8

    C5 & C6 & C7 & C8 --> A9 & A10

    A9 --> E11 & E12
    A10 --> E11 & E12

    E11 & E12 --> GND

    %% Congested Links with Background Load
    BG -.->|"55G on E0→A3"| A3
    BG -.->|"45G on A3→C5"| C5
    BG -.->|"35G on C8→A10"| A10
    BG -.->|"30G on A10→E12"| E12

    linkStyle default stroke:#546e7a,stroke-width:1.5px;
    linkStyle 28,29,30,31 stroke:#e57373,stroke-width:1.5px;
```

*Nominal link capacities: `Edge–Agg` = 100 Gbps, `Agg–Core` = 80 Gbps, virtual links to `Sink 13` = 130 Gbps.*

## Benchmark Results

Comparison with convergence tolerance $\varepsilon = 10^{-5}$:

| Algorithm | Iterations | Execution Time | System Delay $D(f^*)$ | Max Port Utilization | Notes |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **ECMP (Standard)** | `1` | `< 1 µs` | **54.5174** | **95.0%** | Oblivious to load; severe buffer buildup. |
| **WCMP (Local Residual)** | `1` | `1 µs` | **36.6274** | **81.7%** | Greedy 1-hop weights; hits upper-tier bottlenecks. |
| **Frank–Wolfe (Classical)** | `2000+` *(cap)* | `16.531 ms` | **34.635743** | **74.9%** | Slow zig-zagging near optimum; **56x slower**. |
| **Kirchhoff-TE (Proposed)** | **`32`** | **`294 µs`** | **34.614492** | **74.9%** | **Finds global optimum in 0.29 ms across all tiers.** |

## Quick Start

```bash
go mod init kirchhoff-te
go get gonum.org/v1/gonum/mat
go run main.go
```

## Reference

* S. V. Zolotarev, *"Statistical Analysis of Information Systems by the Tensor Method in the Presence of Random Distortions"*, PhD Thesis (01.04.03 — Radiophysics), Voronezh State University, 2008, Chapter 2 (*"Algorithm for Finding the Extremum of a Convex Objective Function under Constraints: An Energetic Approach"*).
