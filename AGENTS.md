# AGENTS.md

Read `CONSTRAINTS.md` before writing code. Do not weaken it to make a change pass.

## Project Overview

This project, `spinswift`, is a command-line application written in Swift for performing atomic spin simulations. It targets the macOS and Debian 12/13 platforms. Based on the source code, it appears to be a tool for solid-state physics research, specifically for simulating properties of magnetic materials. The main application simulates the behavior of Nickel in a face-centered cubic (FCC) crystal lattice to determine its Curie temperature. The project relies on the GNU Scientific Library (GSL) and PythonKit for numerical calculations and Python interoperability, respectively.
The interoperability with Python is performed using the astral-uv package manager for adding Python modules. The project uses the `Uv.swift` component to automatically configure the Python environment by detecting the project root via the `.python-version` file and the `.venv` directory.
First be sure to synchronize the requested python modules by running the following command:

```bash
uv sync
source .venv/bin/activate
```

## Building and Running

The project uses the Swift Package Manager for building, running, and testing.

### Building

To build the project library, ensure you have Swift 6.4 or later installed. Then run the following command:

```bash
swift build
```

### Running

To run the simulation programs that use the library, use the following command:

```bash
source .venv/bin/activate
cd Examples
swift run CurieTemperatureNi
```

### Testing

To run the test suite for the library, use the following command:

```bash
PYTHON_LOADER_LOGGING=TRUE PYTHON_VERSION=$(cat .python-version) swift test
```

### Documentation

DocC `generate-documentation` / `preview-documentation` commands require a DocC plugin in `Package.swift`; none is currently configured. Once added, commands are:

```bash
swift package generate-documentation
swift package --disable-sandbox preview-documentation --target Spinswift
```
When you need to search docs, use `context7` tools.

## Development Conventions

*   **Testing:** The project uses the Swift Testing framework for comprehensive testing. Test coverage includes:
    - **Unit Tests**: Individual component testing for periodic table data, linear algebra operations, and spin dynamics
    - **Precision Tests**: Floating-point calculations with strict tolerances (1e-15 for GSL, 1e-9 for linear algebra)
    - **Integration Tests**: GSL library integration with tests for Bessel, exponential, error, gamma, trigonometric, logarithmic, and power functions
    - **Property Tests**: Mathematical property verification including matrix trace, determinant, inverse, and operator overloading
*   **Dependencies:** The project has system dependencies on the GNU Scientific Library (GSL) and PythonKit. GSL must be installed on the system, and `Package.swift` specifies how to locate it using `pkg-config`. PythonKit is a Swift Package Manager dependency.
*   **Code Structure:** The core functionalities are abstracted into different files within the `Sources/spinswift/core/` directory. Each file is formatted using `swift-format format -i file.swift`

## Core Components

### Main Simulation Files


1. **Atom.swift** - Manages atomic properties and spin dynamics:
   - Atomic structure with position, spin moments, and physical properties
   - Implementation of the dLLB (dynamic Landau-Lifshitz-Bloch) equation
   - Quantum and classical thermostat models
   - Integration methods (Euler, RK4, Symplectic, and closed-form solutions)

2. **SimulationProgram.swift** - Manages different simulation programs:
   - **Curie Temperature**: Simulates multi-spin dynamics with temperature sweep
   - **Optical Pulse**: Simulates laser pulse effects on magnetization
   - **Time Dynamics**: Simulates individual or multi-spin dynamics

3. **Interaction.swift** - Manages interactions between atoms:
   - Exchange interactions
   - Dzyaloshinskii-Moriya Interaction (DMI)
   - Zeeman field
   - Damping
   - Uniaxial anisotropy
   - Demagnetizing field
   - Stochastic field (thermal field)
   - Spin-transfer torque (STT) supporting field-like and damping-like amplitudes
   - Field recalculation and state management through `update()` and JSON serialization

4. **Integration.swift** - Handles numerical integration:
   - Euler integration
   - Runge-Kutta 4th order (RK4) integration
   - Symplectic evolution methods (`evolveSymplectic`)
   - Time evolution of spin systems

5. **Analysis.swift** - Provides analysis tools:
   - Magnetization calculation
   - Magnetic susceptibility
   - Spin temperature calculation
   - Energy and torque analysis

### Supporting Files

6. **PeriodicTable.swift** - Comprehensive periodic table data:
   - Atomic numbers and symbols
   - Atomic masses
   - Atomic radii (empirical, calculated, van der Waals)
   - Lookup functions for element properties

7. **Constants.swift** - Physical constants:
   - Elementary charge
   - Bohr magneton
   - Boltzmann constant
   - Planck constant
   - Gyromagnetic ratio
   - Conversion factors

8. **Configuration.swift** - Crystal structure generation and Configuration:
   - **CIFReader**: Reads Crystallographic Information Files (.cif) using Pymatgen to extract lattice parameters, atomic positions, and symmetry data.
   - Unit cell definitions and Supercell generation
   - Atom substitution methods (Random and Specific)
   - Boundary conditions
   - Distance calculations with periodic boundary conditions

9. **LaserHeating.swift** - Laser excitation and heating:
    - Two-Temperature (2TM) model (active)
    - Private inactive Three-Temperature (3TM) equations
    - Gaussian pulse simulation with `computeInstantPower(time:)`
    - Electron-phonon coupling in active 2TM
    - Temperature evolution using `advanceTemperaturesGaussian(method:Δt:)` with `euler`, `rk1`, `rk2`, `rk4`

10. **FileManagement.swift** - Data I/O:
    - Save simulation results to files
    - File handling utilities

11. **VectorLinearAlgebra.swift** - 3D vector operations:
    - Vector arithmetic (addition, subtraction)
    - Cross and dot products
    - Outer products
    - Distance calculations
    - Normalization

12. **MatrixLinearAlgebra.swift** - 3x3 matrix operations:
    - Matrix arithmetic
    - Trace, determinant, inverse
    - Transpose, cofactor, adjoint
    - Matrix-vector multiplication
    - Matrix exponentiation

13. **Thermostat.swift** - Thermostat models:
    - Classical thermostat
    - Quantum thermostat (quadratic and quartic)
    - Thermal coefficient calculations
    - Gauss-Legendre integration

14. **Uv.swift** - Python environment management:
    - Provides `PythonEnvironment.configure()` to automate `PythonKit` setup
    - Locates the project root by searching parent directories for `.python-version` and `.venv`
    - Automatically discovers the corresponding `uv`-managed Python installation in `~/.local/share/uv/python`
    - Sets the `PYTHON_LIBRARY` environment variable and initializes `sys.path`, ensuring the project's virtual environment site-packages are included

15. **Miscellaneous.swift** - Miscellaneous utilities:
    - Additional helper functions and utilities

16. **Errors.swift** - Error handling:
    - SpinswiftError enum for JSON encoding/decoding errors
    - Custom error descriptions

## Simulation Programs

The project supports multiple simulation programs:

### 1. Curie Temperature
Simulates multi-spin dynamics with temperature sweep to determine the Curie curve.
- Sweeps temperature from T_initial to T_final
- Calculates magnetization and susceptibility
- Outputs magnetization vs temperature data

### 2. Optical Pulse
Simulates laser pulse effects on magnetization:
- Gaussian pulse excitation
- Two-Temperature (2TM) Model for electron-phonon dynamics (active)
- Magnetization dynamics under laser heating

### 3. Time Dynamics
Simulates individual or multi-spin dynamics:
- Time evolution of spin systems
- Various magnetic interactions
- Integration over specified time intervals

### 4. Paramagnetic Spins
`SimulationProgram.Program.paramagneticSpins` is recognized but not implemented; `simulate(program:inputs:)` throws `SpinswiftError.programNotImplemented`. No paramagnetic implementation is wired.

### 5. Macrospin with dLLB
`SimulationProgram.Program.macrospin` is listed by `printAvailablePrograms()` but not implemented; `simulate(program:inputs:)` throws `SpinswiftError.programNotImplemented`. Simplified single-particle dLLB can be constructed directly with `Atom` + `dllb_euler`/`dllb_rk4`, user-defined external fields, and supported integration methods.

## Key Features

- **Multi-scale simulations**: From single spins to crystal lattices
- **Quantum/Classical Thermostats**: active 2TM laser heating; private inactive 3TM equations present
- **Multiple integration methods**: Euler, RK4, and Symplectic integrators for different accuracy and stability needs
- **Comprehensive analysis**: Magnetization, energy, susceptibility
- **Crystal structure generation**: Supercell replication from arbitrary unit cells; CIF loading; custom/FCC/BCC unit cells when supplied; atom substitution
- **Laser heating simulations**: For ultrafast magnetism studies
- **Periodic boundary conditions**: For realistic bulk material simulations
- **Extensive testing**: Unit tests for core functionality

## Physical Models

The project implements several key physical models:

1. **dLLB Equation**: Dynamic Landau-Lifshitz-Bloch equation for spin dynamics ([see dLLBS](https://arxiv.org/abs/2510.04562)) 
2. **Two-Temperature Model (TTM)**: For laser heating simulations ([see applications](https://arxiv.org/abs/2502.07375)); private inactive Three-Temperature (3TM) `LHS3TM` equations present
3. **Exchange Interactions**: Heisenberg exchange between spins
4. **Dzyaloshinskii-Moriya Interaction (DMI)**: Chiral interaction between neighboring spins
5. **Zeeman Field**: External magnetic field effects
6. **Anisotropy**: Uniaxial magnetic anisotropy
7. **Demagnetizing Field**: Shape anisotropy effects
8. **Spin-Transfer Torque (STT)**: Includes both field-like and damping-like torque components

## Mathematical Foundation

The codebase includes robust mathematical implementations:
- Vector and matrix algebra
- Numerical integration methods (including symplectic integrators)
- Statistical mechanics calculations
- Quantum statistical distributions
- Integration using Gauss-Legendre quadrature

## Examples

The project includes example implementations in the `Examples/` directory:

### CurieTemperatureNi
This example demonstrates a Nickel Curie temperature simulation:
- **main.swift**: Main simulation program for Nickel FCC crystal. It loads the crystal structure from `Ni.cif` using the `CIFReader` class.
- **Package.swift**: Defined in the root `Examples/Package.swift`; product `CurieTemperatureNi`

### sLLG
Example demonstrating stochastic Landau-Lifshitz-Gilbert dynamics:
- Loads `Ni.cif` using Pymatgen `CifParser`; calls `make_supercell([1,1,1])`
- Uses `LLG_Euler` integration for magnetization dynamics
- Real-time visualization using `matplotlib` via `PythonKit`

### SimpleTest
Minimal example verifying the environment:
- Checks Python interoperability and `numpy` integration
- Validates CIF file parsing using `pymatgen.io.cif.CifParser` on `Ni.cif`

## Testing Strategy

The project uses the Swift Testing framework. The test suite is located in `Tests/spinswiftTests/spinswiftTests.swift` and provides comprehensive coverage of the application's core functionalities.

### Unit and Precision Tests
-   **Periodic Table Data**: Verifies the accuracy of element data lookups, such as atomic radius and symbol (`testPeriodicTable`).
-   **Linear Algebra Operations**: Covers `Matrix3` and `Vector3` operations, including initializers, arithmetic operators (+, -, *, **), and mathematical properties (trace, determinant, inverse, etc.). Precision for floating-point comparisons is set to `1e-9` (`testLinearAlgebra`).
-   **Spin Dynamics Model**: `testThermostat` verifies `computeThermalCoefficient()` for classical, `quantum2` (quadratic), and `quantum4` (quartic) thermostats; `testDLLBZeroTemperatureConsistency` checks `dllb_rk4` against `llg_symplectic` at zero temperature; `testAtomIntegrationPrecession` checks precession integrators.

### Integration Tests
-   **GNU Scientific Library (GSL)**: Validates the correctness of various GSL special functions (Bessel, gamma, erf, etc.) by comparing them against known values with a strict tolerance of `1e-15` (`testGSL`).
-   **Python Interoperability (PythonKit & Pymatgen)**:
    -   Confirms that Swift can correctly interact with Python libraries via `PythonKit`.
    -   The test (`testPymatgenCoreStructureLattice`) calls `PythonEnvironment.configure()`; `Uv.swift` clears and rebuilds `sys.path` and appends `.venv/lib/python3.11/site-packages` when it exists (Python version read from `.python-version`, currently 3.11), ensuring `pymatgen` is importable.
    -   It loads a crystal structure from a CIF file (`Assets/Fe.cif`) using `pymatgen.core.Structure.from_file`.
    -   It verifies the loaded structure's lattice parameters (a, b, c, alpha, beta, gamma) and confirms the atomic species is Fe.

## Behavioral for coding
**Tradeoff:** These guidelines bias toward caution over speed. For trivial tasks, use judgment.

### 1. Think Before Coding

**Don't assume. Don't hide confusion. Surface tradeoffs.**

Before implementing:
- State your assumptions explicitly. If uncertain, ask.
- If multiple interpretations exist, present them - don't pick silently.
- If a simpler approach exists, say so. Push back when warranted.
- If something is unclear, stop. Name what's confusing. Ask.

### 2. Simplicity First

**Minimum code that solves the problem. Nothing speculative.**

- No features beyond what was asked.
- No abstractions for single-use code.
- No "flexibility" or "configurability" that wasn't requested.
- No error handling for impossible scenarios.
- If you write 200 lines and it could be 50, rewrite it.

Ask yourself: "Would a senior engineer say this is overcomplicated?" If yes, simplify.

### 3. Surgical Changes

**Touch only what you must. Clean up only your own mess.**

When editing existing code:
- Don't "improve" adjacent code, comments, or formatting.
- Don't refactor things that aren't broken.
- Match existing style, even if you'd do it differently.
- If you notice unrelated dead code, mention it - don't delete it.

When your changes create orphans:
- Remove imports/variables/functions that YOUR changes made unused.
- Don't remove pre-existing dead code unless asked.

The test: Every changed line should trace directly to the user's request.

### 4. Goal-Driven Execution

**Define success criteria. Loop until verified.**

Transform tasks into verifiable goals:
- "Add validation" → "Write tests for invalid inputs, then make them pass"
- "Fix the bug" → "Write a test that reproduces it, then make it pass"
- "Refactor X" → "Ensure tests pass before and after"

For multi-step tasks, state a brief plan:
```
1. [Step] → verify: [check]
2. [Step] → verify: [check]
3. [Step] → verify: [check]
```

Strong success criteria let you loop independently. Weak criteria ("make it work") require constant clarification.
