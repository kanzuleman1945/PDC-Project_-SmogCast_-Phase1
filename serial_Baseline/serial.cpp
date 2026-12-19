#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <filesystem>
#include <stdexcept>

using namespace std;
namespace fs = std::filesystem;

// ======================================================
// SMOGCAST SERIAL BASELINE
// ======================================================

// Model parameters
const double K = 50.0;
const double MAX_WIND = 3.0;

// Temporary assumption: official decay coefficient not supplied.
const double LAMBDA = 0.0;

// Illustrative threshold; confirm official value with instructor.
const double PM_THRESHOLD = 35.0;

struct Forcing {
    double emission = 0.0;
    double windU = 0.0;
    double windV = 0.0;
    double temperature = 0.0;
    double humidity = 0.0;
};

struct Hotspot {
    int row;
    int col;
    double value;
};

struct Config {
    int rows;
    int cols;
    int stepsPerHour;
    double dx;
    string datasetFolder;
    string outputFolder;
};

// ======================================================
// SELECT SIMULATION TIER
// ======================================================

Config selectTier(string tier) {

    Config config;

    if (tier == "S" || tier == "s") {

        config.rows = 120;
        config.cols = 120;
        config.dx = 1000.0;
        config.stepsPerHour = 25;
        config.datasetFolder = "Tier_S_120x120";
        config.outputFolder = "Results_S";

    }
    else if (tier == "M" || tier == "m") {

        config.rows = 480;
        config.cols = 480;
        config.dx = 250.0;
        config.stepsPerHour = 109;
        config.datasetFolder = "Tier_M_480x480";
        config.outputFolder = "Results_M";

    }
    else {
        throw runtime_error("Invalid tier. Use S or M.");
    }

    return config;
}

// ======================================================
// LOAD INITIAL CONDITIONS
// ======================================================

void loadInitialGrid(
    const string& filename,
    vector<double>& grid,
    int rows,
    int cols
) {

    ifstream file(filename);

    if (!file.is_open()) {
        throw runtime_error("Cannot open: " + filename);
    }

    string line;

    // Skip header
    getline(file, line);

    int count = 0;

    while (getline(file, line)) {

        if (line.empty()) {
            continue;
        }

        stringstream ss(line);

        string rowText, colText, valueText;

        getline(ss, rowText, ',');
        getline(ss, colText, ',');
        getline(ss, valueText, ',');

        int row = stoi(rowText);
        int col = stoi(colText);
        double value = stod(valueText);

        if (row < 0 || row >= rows ||
            col < 0 || col >= cols) {
            throw runtime_error("Invalid initial grid coordinates.");
        }

        grid[row * cols + col] = value;

        count++;
    }

    if (count != rows * cols) {
        throw runtime_error(
            "Initial grid record count mismatch. Expected "
            + to_string(rows * cols)
            + ", received "
            + to_string(count)
        );
    }

    cout << "Initial grid loaded: " << count << " cells\n";
}

// ======================================================
// LOAD EXACTLY ONE HOUR OF FORCING DATA
// ======================================================

void loadHourlyForcing(
    ifstream& file,
    vector<Forcing>& forcing,
    int rows,
    int cols,
    int expectedHour
) {

    string line;

    int count = 0;

    // CRITICAL FIX:
    // Read exactly rows * cols records, not the entire CSV.
    while (count < rows * cols && getline(file, line)) {

        if (line.empty()) {
            continue;
        }

        stringstream ss(line);

        string hourText;
        string rowText;
        string colText;
        string emissionText;
        string windUText;
        string windVText;
        string temperatureText;
        string humidityText;

        getline(ss, hourText, ',');
        getline(ss, rowText, ',');
        getline(ss, colText, ',');
        getline(ss, emissionText, ',');
        getline(ss, windUText, ',');
        getline(ss, windVText, ',');
        getline(ss, temperatureText, ',');
        getline(ss, humidityText, ',');

        int hour = stoi(hourText);
        int row = stoi(rowText);
        int col = stoi(colText);

        if (hour != expectedHour) {

            throw runtime_error(
                "Unexpected hour. Expected: "
                + to_string(expectedHour)
                + ", Found: "
                + to_string(hour)
            );
        }

        if (row < 0 || row >= rows ||
            col < 0 || col >= cols) {

            throw runtime_error("Invalid forcing coordinates.");
        }

        int index = row * cols + col;

        forcing[index].emission = stod(emissionText);
        forcing[index].windU = stod(windUText);
        forcing[index].windV = stod(windVText);
        forcing[index].temperature = stod(temperatureText);
        forcing[index].humidity = stod(humidityText);

        count++;
    }

    if (count != rows * cols) {

        throw runtime_error(
            "Incorrect forcing record count for hour "
            + to_string(expectedHour)
            + ". Expected "
            + to_string(rows * cols)
            + ", received "
            + to_string(count)
        );
    }
}

// ======================================================
// GET GRID VALUE WITH NO-FLUX BOUNDARY ASSUMPTION
// ======================================================

double getValue(
    const vector<double>& grid,
    int row,
    int col,
    int rows,
    int cols
) {

    row = max(0, min(row, rows - 1));
    col = max(0, min(col, cols - 1));

    return grid[row * cols + col];
}

// ======================================================
// PERFORM ONE SERIAL SIMULATION STEP
// ======================================================

void simulateOneStep(
    const vector<double>& current,
    vector<double>& next,
    const vector<Forcing>& forcing,
    int rows,
    int cols,
    double dx,
    double dt
) {

    double dxSquared = dx * dx;

    for (int i = 0; i < rows; i++) {

        for (int j = 0; j < cols; j++) {

            int index = i * cols + j;

            double center = current[index];

            // Four neighbouring cells
            double north = getValue(
                current, i - 1, j, rows, cols
            );

            double south = getValue(
                current, i + 1, j, rows, cols
            );

            double west = getValue(
                current, i, j - 1, rows, cols
            );

            double east = getValue(
                current, i, j + 1, rows, cols
            );

            // ------------------------------------------
            // 1. DIFFUSION
            // ------------------------------------------

            double laplacian =
                (north + south + west + east - 4.0 * center)
                / dxSquared;

            double diffusion = K * laplacian;

            // ------------------------------------------
            // 2. ADVECTION (FIRST-ORDER UPWIND)
            // ------------------------------------------

            double u = forcing[index].windU;
            double v = forcing[index].windV;

            u = max(-MAX_WIND, min(u, MAX_WIND));
            v = max(-MAX_WIND, min(v, MAX_WIND));

            double dCdx;
            double dCdy;

            if (u >= 0.0) {
                dCdx = (center - west) / dx;
            }
            else {
                dCdx = (east - center) / dx;
            }

            if (v >= 0.0) {
                dCdy = (center - north) / dx;
            }
            else {
                dCdy = (south - center) / dx;
            }

            double advection = u * dCdx + v * dCdy;

            // ------------------------------------------
            // 3. DECAY
            // ------------------------------------------

            double decay = LAMBDA * center;

            // ------------------------------------------
            // 4. EMISSIONS
            // ------------------------------------------

            // Convert hourly emission rate to per second.
            double emission =
                forcing[index].emission / 3600.0;

            // ------------------------------------------
            // 5. COMPLETE UPDATE EQUATION
            // ------------------------------------------

            double newValue =
                center + dt *
                (
                    diffusion
                    - advection
                    - decay
                    + emission
                );

            // Non-negative PM2.5 concentration
            next[index] = max(0.0, newValue);
        }
    }
}

// ======================================================
// CALCULATE HOURLY STATISTICS AND TOP 20 HOTSPOTS
// ======================================================

void calculateStatistics(
    const vector<double>& grid,
    int rows,
    int cols,
    int hour,
    ofstream& statsFile,
    ofstream& hotspotFile
) {

    double sum = 0.0;
    double maximum = 0.0;

    int aboveThreshold = 0;

    vector<Hotspot> hotspots;

    hotspots.reserve(rows * cols);

    for (int i = 0; i < rows; i++) {

        for (int j = 0; j < cols; j++) {

            double value = grid[i * cols + j];

            sum += value;

            maximum = max(maximum, value);

            if (value > PM_THRESHOLD) {
                aboveThreshold++;
            }

            hotspots.push_back({ i, j, value });
        }
    }

    double mean = sum / (rows * cols);

    // Find the 20 highest values.
    int topCount = min(20, (int)hotspots.size());

    partial_sort(
        hotspots.begin(),
        hotspots.begin() + topCount,
        hotspots.end(),
        [](const Hotspot& a, const Hotspot& b) {
            return a.value > b.value;
        }
    );

    // Save hourly statistics.
    statsFile
        << hour << ","
        << fixed << setprecision(4)
        << mean << ","
        << maximum << ","
        << aboveThreshold
        << "\n";

    // Save top 20 hotspots.
    for (int i = 0; i < topCount; i++) {

        hotspotFile
            << hour << ","
            << hotspots[i].row << ","
            << hotspots[i].col << ","
            << fixed << setprecision(4)
            << hotspots[i].value
            << "\n";
    }

    cout << "Hour " << setw(2) << hour
         << " | Mean: " << fixed << setprecision(2) << mean
         << " | Maximum: " << maximum
         << " | Above threshold: " << aboveThreshold
         << "\n";
}

// ======================================================
// MAIN FUNCTION
// ======================================================

int main(int argc, char* argv[]) {

    try {

        cout << "\n====================================\n";
        cout << "       SMOGCAST SERIAL BASELINE\n";
        cout << "====================================\n";

        if (argc < 2) {

            cout << "Usage: serial.exe S\n";
            cout << "   or: serial.exe M\n";

            return 1;
        }

        // Select tier.
        Config config = selectTier(argv[1]);

        int rows = config.rows;
        int cols = config.cols;

        int totalCells = rows * cols;

        double dx = config.dx;

        int stepsPerHour = config.stepsPerHour;

        int totalSteps = stepsPerHour * 48;

        double dt = 3600.0 / stepsPerHour;

        cout << "\nSelected Tier: " << argv[1] << "\n";
        cout << "Grid size: " << rows << " x " << cols << "\n";
        cout << "Grid cells: " << totalCells << "\n";
        cout << "Grid spacing: " << dx << " meters\n";
        cout << "Steps per hour: " << stepsPerHour << "\n";
        cout << "Total steps: " << totalSteps << "\n";
        cout << "Time step: " << dt << " seconds\n";

        // Verify stability.
        double dtMax =
            0.9 /
            (
                (MAX_WIND + MAX_WIND) / dx
                + (4.0 * K) / (dx * dx)
            );

        cout << "Maximum stable dt: " << dtMax << " seconds\n";

        if (dt > dtMax) {
            throw runtime_error("Timestep violates stability condition.");
        }

        // Input files.
        string initialPath =
            config.datasetFolder + "/initial_conditions.csv";

        string forcingPath =
            config.datasetFolder + "/hourly_forcing.csv";

        // Output files.
        fs::create_directories(config.outputFolder);

        string statsPath =
            config.outputFolder + "/hourly_statistics.csv";

        string hotspotsPath =
            config.outputFolder + "/top20_hotspots.csv";

        // Allocate grids.
        vector<double> current(totalCells, 0.0);
        vector<double> next(totalCells, 0.0);

        // Allocate one hour of forcing data.
        vector<Forcing> forcing(totalCells);

        // ----------------------------------------------
        // DATA LOADING
        // ----------------------------------------------

        auto totalStart = chrono::steady_clock::now();

        auto loadStart = chrono::steady_clock::now();

        loadInitialGrid(
            initialPath,
            current,
            rows,
            cols
        );

        ifstream forcingFile(forcingPath);

        if (!forcingFile.is_open()) {
            throw runtime_error("Cannot open hourly forcing CSV.");
        }

        // Skip forcing CSV header.
        string header;
        getline(forcingFile, header);

        auto loadEnd = chrono::steady_clock::now();

        double loadingTime =
            chrono::duration<double>(loadEnd - loadStart).count();

        cout << "\nData loading completed.\n";

        // ----------------------------------------------
        // OPEN OUTPUT FILES
        // ----------------------------------------------

        ofstream statsFile(statsPath);
        ofstream hotspotFile(hotspotsPath);

        if (!statsFile.is_open() || !hotspotFile.is_open()) {
            throw runtime_error("Cannot create result CSV files.");
        }

        statsFile
            << "Hour,Mean_PM25,Maximum_PM25,Cells_Above_Threshold\n";

        hotspotFile
            << "Hour,Row,Column,PM25\n";

        // ----------------------------------------------
        // START SIMULATION
        // ----------------------------------------------

        cout << "\nStarting serial simulation...\n\n";

        auto simulationStart = chrono::steady_clock::now();

        for (int hour = 0; hour < 48; hour++) {

            // Read exactly one hour of forcing data.
            loadHourlyForcing(
                forcingFile,
                forcing,
                rows,
                cols,
                hour
            );

            // Perform all timesteps for this hour.
            for (int step = 0; step < stepsPerHour; step++) {

                simulateOneStep(
                    current,
                    next,
                    forcing,
                    rows,
                    cols,
                    dx,
                    dt
                );

                // Double buffering.
                current.swap(next);
            }

            // Calculate statistics after each hour.
            calculateStatistics(
                current,
                rows,
                cols,
                hour + 1,
                statsFile,
                hotspotFile
            );
        }

        auto simulationEnd = chrono::steady_clock::now();

        statsFile.close();
        hotspotFile.close();
        forcingFile.close();

        double simulationTime =
            chrono::duration<double>(
                simulationEnd - simulationStart
            ).count();

        auto totalEnd = chrono::steady_clock::now();

        double totalTime =
            chrono::duration<double>(
                totalEnd - totalStart
            ).count();

        // ----------------------------------------------
        // PERFORMANCE SUMMARY
        // ----------------------------------------------

        cout << "\n====================================\n";
        cout << "       SIMULATION COMPLETED\n";
        cout << "====================================\n";

        cout << fixed << setprecision(4);

        cout << "Tier: " << argv[1] << "\n";

        cout << "Total cells: " << totalCells << "\n";

        cout << "Total simulation steps: " << totalSteps << "\n";

        cout << "Data loading time: "
             << loadingTime << " seconds\n";

        cout << "Simulation execution time: "
             << simulationTime << " seconds\n";

        cout << "Total execution time: "
             << totalTime << " seconds\n";

        cout << "\nGenerated files:\n";
        cout << statsPath << "\n";
        cout << hotspotsPath << "\n";

        cout << "\nSimulation finished successfully!\n";

    }
    catch (const exception& e) {

        cerr << "\nERROR: " << e.what() << "\n";

        return 1;
    }

    return 0;
}