# 🌫️ SmogCast – 48-Hour PM2.5 Forecasting Simulation

**Parallel and Distributed Computing (PDC) Project**

SmogCast is a Lahore-inspired air pollution forecasting simulation designed to model the movement and concentration of PM2.5 particles over a geographical grid for a 48-hour period.

The project uses numerical simulation techniques to model pollution diffusion, wind-driven advection, emission sources, and pollutant decay. It establishes a serial baseline that will serve as the foundation for future parallel implementations using OpenMP, MPI, and CUDA.

> **Note:** This project uses synthetically generated, Lahore-inspired data. The dataset does not represent actual measured or scientifically validated air quality observations from Lahore.

---

## 🎯 Project Objectives

- Simulate PM2.5 concentration across a geographical grid.
- Model pollutant diffusion and wind-driven movement.
- Incorporate synthetic emission sources and meteorological conditions.
- Implement a serial simulation baseline in C++.
- Measure execution time and computational workload.
- Establish a foundation for parallel implementations.

---

## 🛠️ Technologies Used

| Technology | Purpose |
|---|---|
| Python | Synthetic dataset generation |
| C++ | Serial simulation implementation |
| GCC / G++ | C++ compilation |
| VS Code | Development environment |
| Git & GitHub | Version control and project hosting |

---

## 🧮 Simulation Model

The simulation uses a five-point stencil to calculate diffusion across neighbouring grid cells.

The main processes include:

- **Diffusion:** Models the spreading of PM2.5 particles between neighbouring cells.
- **Advection:** Models pollutant movement caused by wind.
- **Emission:** Adds pollution from synthetic emission sources.
- **Decay:** Represents pollutant reduction over time.

The simulation uses double buffering to maintain separate current and next concentration grids during each update step.

### Stability Condition

The simulation timestep is selected using the stability condition:

\[
\Delta t \leq \frac{0.9}{\frac{|u|_{\max}+|v|_{\max}}{\Delta x}+\frac{4K}{\Delta x^2}}
\]

Where:

- Δt = Simulation timestep
- Δx = Grid spacing
- K = Diffusion coefficient
- u and v = Wind velocity components

---

## 📊 Simulation Configurations

The project implements two official grid configurations.

| Parameter | Tier S | Tier M |
|---|---:|---:|
| Grid Dimensions | 120 × 120 | 480 × 480 |
| Grid Cells | 14,400 | 230,400 |
| Grid Spacing | 1 km | 250 m |
| Steps per Hour | 25 | 109 |
| Total Simulation Steps | 1,200 | 5,232 |
| Simulation Duration | 48 Hours | 48 Hours |
| Timestep | 144 seconds | 33.0275 seconds |

---

## 📁 Project Structure

```text
SmogCast_Phase1/
│
├── Dataset_Generator/
│   └── generate_smogcast_dataset.py
│
├── Tier_S_120x120/
│   └── metadata.json
│
├── Tier_M_480x480/
│   └── metadata.json
│
├── Serial_Baseline/
│   └── serial.cpp
│
├── Results_S/
│
├── Results_M/
│
├── Documentation/
│   ├── 01_Problem_Analysis.pdf
│   ├── 02_Decomposition_Design.pdf
│   └── 04_Baseline_Performance.pdf
│
├── Old_Files_Backup/
│
├── .gitignore
└── README.md
```

*Generated CSV datasets, simulation results, and compiled executables are excluded from the Git repository through `.gitignore`. They can be regenerated locally.*

---

## ⚙️ Installation and Execution

### 1. Prerequisites

Install the following tools:

- Python 3
- GCC/G++ compiler with C++17 support
- Visual Studio Code
- Git

### 2. Clone the Repository

```bash
git clone https://github.com/kanzuleman1945/PDC-Project_-SmogCast_-Phase1.git
```

Navigate to the project directory:

```bash
cd PDC-Project_-SmogCast_-Phase1
```

### 3. Generate the Synthetic Dataset

Run the Python dataset generator:

```bash
python Dataset_Generator/generate_smogcast_dataset.py
```

This generates the initial conditions and hourly forcing datasets for the simulation configurations.

### 4. Compile the Serial Baseline

Run:

```bash
g++ -O3 -std=c++17 Serial_Baseline/serial.cpp -o Serial_Baseline/serial.exe
```

### 5. Execute Tier S

```powershell
.\Serial_Baseline\serial.exe S
```

### 6. Execute Tier M

```powershell
.\Serial_Baseline\serial.exe M
```

---

## 📈 Serial Baseline Performance

Both configurations were successfully executed using the serial C++ implementation.

### Execution Time

| Performance Metric | Tier S | Tier M |
|---|---:|---:|
| Data Loading Time | 0.0391 s | 0.2340 s |
| Simulation Execution Time | 2.5793 s | 40.7191 s |
| Total Execution Time | **2.6199 s** | **40.9556 s** |
| Execution Status | Successful | Successful |

### Computational Workload

**Tier S:**

120 × 120 × 1,200 = 17,280,000 cell updates.

**Tier M:**

480 × 480 × 5,232 = 1,205,452,800 cell updates.

Tier M performs approximately 69.8 times more cell updates than Tier S.

These measurements establish the serial performance baseline for future parallel performance comparisons.

*Timings represent individual serial runs on the development system and may vary across hardware.*

---

## 📄 Generated Results

The serial implementation generates two output files for each configuration.

### 1. hourly_statistics.csv

Contains hourly simulation statistics:

- Hour
- Mean PM2.5 concentration
- Maximum PM2.5 concentration
- Number of cells above the configured threshold

### 2. top20_hotspots.csv

Contains the top 20 PM2.5 concentration locations for each simulated hour:

- Hour
- Row
- Column
- PM2.5 concentration

---

## 📚 Project Documentation

The `Documentation` folder contains the Phase 1 project reports:

| Document | Description |
|---|---|
| 01 – Problem Analysis | Problem formulation, objectives, requirements, and stakeholders |
| 02 – Decomposition Design | Dependency analysis, data decomposition, and parallelization strategy |
| 04 – Baseline Performance | Serial implementation, workload analysis, and execution measurements |

---

## 🚀 Future Work

The next phase focuses on developing parallel implementations and comparing their performance.

Planned technologies:

- **OpenMP:** Shared-memory parallel processing.
- **MPI:** Distributed-memory parallel processing.
- **CUDA:** GPU-based parallel processing.

Additional project requirements include ensemble simulations, district-level statistics, population-weighted exposure, and exceedance-probability analysis.

---

## ⚠️ Current Implementation Limitations

- The dataset is synthetic and not based on actual Lahore air quality measurements.
- The current serial implementation provides global hourly statistics and top-20 hotspots.
- Ensemble simulations and district-level analysis are not yet implemented.
- Population-weighted exposure and official exceedance-probability maps remain future implementation tasks.
- Some model parameters and assumptions require confirmation against the instructor's reference specification.

---

## 👩‍💻 Author

**Kanzul Eman**

Computer Science Student  
Parallel and Distributed Computing Project

GitHub: [@kanzuleman1945](https://github.com/kanzuleman1945)

---

*SmogCast – Building a foundation for parallel air pollution forecasting.*
