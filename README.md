# Order-Preserving Pattern Matching with Scaling

## Overview

This repository contains the source code and input data
used in the experiments for order-preserving pattern matching (OPPM)
and OPPM with scaling.

All programs are implemented in C++ using Microsoft Visual Studio 2022.

## Project Structure

The Visual Studio solution consists of four projects:

| Project | Description |
| --- | --- |
| `ScaledOPPM` | Experiments on randomly generated strings (RAND). |
| `ScaledOPPM_DJIA` | Experiments on the Dow Jones Industrial Average (DJIA) data. |
| `ScaledOPPM_PM2.5` | Experiments on fine particulate matter concentration (PM2.5) data. |
| `ScaledOPPM_Power` | Experiments on household power consumption (POWER) data. |

## How to Run

1. Clone or download this repository.
2. Open the solution (.sln) file in Visual Studio 2022.
3. Select the project to execute and set it as the startup project.
4. Build and run the project.

The input data are included in this repository.
Please preserve the original directory structure when running the programs.

## Experiments for RAND

The `ScaledOPPM` project contains three source files, each of which
defines a separate `main()` function for a different experiment.

| Source File | Description |
| --- | --- |
| `main_KMP.cpp` | Experiments with a fixed text length (n = 1,000,000), varying the alphabet size and pattern length (m). |
| `main_KMP_monotonic.cpp` | Experiments on strictly increasing texts and patterns, varying n with an alphabet size of n (integers from 1 to n) and a fixed pattern length (m = 7). |
| `main_KMP_tLen.cpp` | Experiments with varying text lengths from 100,000 to 1,000,000 in increments of 100,000, with a fixed alphabet size of 26 and pattern length (m = 7). |

Only one of these three source files should be included in the build
at a time.

To select an experiment:

1. Right-click each of the two unused source files in Solution Explorer.
2. Select **Properties > General**.
3. Set **Excluded From Build** to **Yes**.
4. Ensure that **Excluded From Build** is set to **No** for the
   source file corresponding to the desired experiment.
5. Build and run the project.
