// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// Runs built-in spin-dynamics simulation programs.
///
/// Select a program with `Program` and pass `Inputs` to `simulate(program:inputs:)`.
/// `curieTemperature`, `opticalPulse`, and `timeDynamics` are implemented. `paramagneticSpins`
/// and `macrospin` are recognized identifiers listed by `printAvailablePrograms()` but are not
/// implemented; `simulate(program:inputs:)` throws for them.
public class SimulationProgram: Codable {

  /// Built-in simulation programs identified by their string raw values.
  ///
  /// Raw values are `"curie_temperature"`, `"optical_pulse"`, `"time_dynamics"`,
  /// `"paramagnetic_spins"`, and `"macrospin"`.
  public enum Program: String, CaseIterable, Codable, Equatable {
    /// Sweeps temperature to compute magnetization and susceptibility.
    case curieTemperature = "curie_temperature"

    /// Simulates laser pulse excitation with the two-temperature model.
    case opticalPulse = "optical_pulse"

    /// Evolves spins over time under the configured interactions.
    case timeDynamics = "time_dynamics"

    /// Recognized for compatibility; currently not implemented.
    case paramagneticSpins = "paramagnetic_spins"

    /// Listed as an available program identifier; currently not implemented.
    case macrospin = "macrospin"
  }

  /// Spin-integration methods supported by the simulation programs.
  ///
  /// Raw values (`"llg_euler"`, `"llg_symplectic"`, `"llg_symplectic_full"`, `"dllb_euler"`,
  /// and `"dllb_rk4"`) match the method names accepted by `Integrator.evolve` and the atom
  /// integration routines.
  public enum IntegrationMethod: String, CaseIterable, Codable, Equatable {
    /// Explicit Euler integration of the Landau-Lifshitz-Gilbert equation.
    case llgEuler = "llg_euler"

    /// Symplectic integration of the Landau-Lifshitz-Gilbert equation.
    case llgSymplectic = "llg_symplectic"

    /// Full symplectic integration of the Landau-Lifshitz-Gilbert equation.
    case llgSymplecticFull = "llg_symplectic_full"

    /// Explicit Euler integration of the dynamic Landau-Lifshitz-Bloch equation.
    case dllbEuler = "dllb_euler"

    /// Fourth-order Runge-Kutta integration of the dynamic Landau-Lifshitz-Bloch equation.
    case dllbRK4 = "dllb_rk4"
  }

  /// The integrator and interaction configuration used by the simulation programs.
  public var integrator: Integrator

  /// Creates a simulation program around an integrator.
  /// - Parameter integrator: The integrator to use. Defaults to a new `Integrator`.
  public init(_ integrator: Integrator = Integrator()) {
    self.integrator = integrator
  }

  private enum CodingKeys: String, CodingKey {
    case integrator = "I"
  }

  /// Input parameters shared by the simulation programs.
  ///
  /// Each program uses a subset of these values. See `runCurieTemperature(inputs:)`,
  /// `runOpticalPulse(inputs:)`, and `runTimeDynamics(inputs:)` for the fields each program
  /// observes.
  public struct Inputs: Codable {
    /// The spin-integration method used by time-dynamics simulations.
    ///
    /// Supported values are `.llgEuler`, `.llgSymplectic`, `.llgSymplecticFull`, `.dllbEuler`,
    /// and `.dllbRK4`.
    public var integrationMethod: IntegrationMethod
    /// The initial temperature in kelvin.
    public var initialTemperature: Double
    /// The temperature increment in kelvin used by the Curie-temperature sweep.
    public var ΔT: Double
    /// The final temperature in kelvin.
    public var finalTemperature: Double
    /// The integration time step in picoseconds.
    public var Δt: Double
    /// The simulation duration in picoseconds.
    public var finalTime: Double
    /// The thermostat model.
    public var thermostat: Thermostat

    private enum CodingKeys: String, CodingKey {
      case integrationMethod = "method"
      case initialTemperature
      case ΔT
      case finalTemperature
      case Δt
      case finalTime
      case thermostat
    }

    /// Creates simulation inputs with default values.
    ///
    /// Temperatures are in kelvin and time quantities are in picoseconds.
    /// - Parameters:
    ///   - integrationMethod: The spin-integration method. Defaults to `.dllbRK4`.
    ///   - initialTemperature: The initial temperature in kelvin. Defaults to `0`.
    ///   - ΔT: The temperature increment in kelvin. Defaults to `0`.
    ///   - finalTemperature: The final temperature in kelvin. Defaults to `0`.
    ///   - Δt: The integration time step in picoseconds. Defaults to `0`.
    ///   - finalTime: The simulation duration in picoseconds. Defaults to `0`.
    ///   - thermostat: The thermostat model. Defaults to a new `Thermostat`.
    public init(
      integrationMethod: IntegrationMethod = .dllbRK4,
      initialTemperature: Double = 0,
      ΔT: Double = 0,
      finalTemperature: Double = 0,
      Δt: Double = 0,
      finalTime: Double = 0,
      thermostat: Thermostat = Thermostat()
    ) {
      self.integrationMethod = integrationMethod
      self.initialTemperature = initialTemperature
      self.ΔT = ΔT
      self.finalTemperature = finalTemperature
      self.Δt = Δt
      self.finalTime = finalTime
      self.thermostat = thermostat
    }
  }

  /// Prints the available simulation program identifiers.
  ///
  /// Each identifier is printed on its own line. Identifiers for programs that are recognized but
  /// not yet implemented are included.
  public static func printAvailablePrograms() {
    let identifiers: String = Program.allCases.map { $0.rawValue }.joined(separator: "\n")
    print("Available programs:\n\(identifiers)")
  }

  /// Runs a built-in simulation program.
  ///
  /// Dispatches `program` to the corresponding simulation method using `inputs`.
  /// - Parameters:
  ///   - program: The simulation program to run.
  ///   - inputs: The simulation inputs.
  /// - Throws: `SpinswiftError.programNotImplemented` when `program` is `.paramagneticSpins`
  ///   or `.macrospin`.
  public func simulate(program: Program, inputs: Inputs) throws {
    switch program {
    case .curieTemperature:
      runCurieTemperature(inputs: inputs)
    case .opticalPulse:
      runOpticalPulse(inputs: inputs)
    case .timeDynamics:
      runTimeDynamics(inputs: inputs)
    case .paramagneticSpins, .macrospin:
      throw SpinswiftError.programNotImplemented(program.rawValue)
    }
  }

  /// Runs the Curie-temperature sweep.
  ///
  /// Sweeps temperature from `inputs.initialTemperature` to `inputs.finalTemperature` in steps of
  /// `inputs.ΔT`, evolves spin dynamics with fixed `IntegrationMethod.dllbRK4`, and streams
  /// temperature, magnetization, and susceptibility columns to `Output_CurieTemp.dat`.
  ///
  /// Uses `inputs.finalTime`, `inputs.Δt`, and `inputs.thermostat`. `inputs.integrationMethod` is
  /// ignored because this program always uses `IntegrationMethod.dllbRK4`.
  /// - Parameter inputs: The simulation inputs.
  public func runCurieTemperature(inputs: Inputs) {
    var T: Double = inputs.initialTemperature
    let finalTime: Double = inputs.finalTime
    let Δt: Double = inputs.Δt
    let finalTemperature: Double = inputs.finalTemperature
    let ΔT: Double = inputs.ΔT
    let thermostat: Thermostat = inputs.thermostat

    let analysis: Analysis = Analysis(integrator.interaction.atoms)
    let streamer: FileStreamer? = try? FileStreamer(fileName: "Output_CurieTemp")

    while T < finalTemperature {
      let fileName: String = "CT_T_" + String(format: "%.0f", T)
      thermostat.T = T
      integrator.evolve(
        finalTime: finalTime, Δt: Δt, method: IntegrationMethod.dllbRK4.rawValue,
        fileName: fileName, thermostat: thermostat)
      let summary: (vector: Vector3, length: Double) = analysis.computeMagnetizationSummary()
      let χ: Matrix3 = analysis.computeSusceptibility()
      let line: String =
        "\(T)\t\(summary.vector.x)\t\(summary.vector.y)\t\(summary.vector.z)\t\(summary.length)\t\(χ.xx)\t\(χ.yy)\t\(χ.zz)\t\(χ.xy)\t\(χ.yz)\t\(χ.zx)"
      streamer?.writeLine(line)
      T += ΔT
    }
    streamer?.close()
  }

  /// Runs the optical-pulse simulation with the two-temperature model.
  ///
  /// Uses a Gaussian pulse and evolves electron, phonon, and spin temperatures while integrating
  /// the atom moments with `IntegrationMethod.dllbRK4`. Results are streamed to
  /// `AOS_FeGd_25pct.dat`.
  ///
  /// Uses `inputs.Δt`, `inputs.finalTime`, and `inputs.thermostat`. The pulse and material
  /// parameters are fixed; `inputs.integrationMethod`, `inputs.initialTemperature`, `inputs.ΔT`,
  /// and `inputs.finalTemperature` are ignored.
  /// - Parameter inputs: The simulation inputs.
  public func runOpticalPulse(inputs: Inputs) {
    let pulse: LaserExcitation.Pulse =
      LaserExcitation.Pulse(form: "Gaussian", fluence: 32.5, duration: 60E-15, delay: 5e-12)
    let heatCapacity: LaserExcitation.TTM.HeatCapacity =
      LaserExcitation.TTM.HeatCapacity(electron: 7E3, phonon: 3e6)
    let coupling: LaserExcitation.TTM.Coupling =
      LaserExcitation.TTM.Coupling(electronPhonon: 60e17)
    let ttm: LaserExcitation.TTM = LaserExcitation.TTM(
      effectiveThickness: 15E-9, initialTemperature: 82, damping: 5E-12,
      heatCapacity: heatCapacity, coupling: coupling)
    let laser: LaserExcitation = LaserExcitation(
      temperatures: .init(
        electron: ttm.initialTemperature, phonon: ttm.initialTemperature,
        spin: ttm.initialTemperature), pulse: pulse, ttm: ttm)
    let Δt: Double = inputs.Δt
    var sl1: [Atom] = []
    var sl2: [Atom] = []

    for atom: Atom in integrator.interaction.atoms {
      if atom.type == 1 {
        sl1.append(atom)
      } else {
        sl2.append(atom)
      }
    }

    let analysis: Analysis = Analysis(integrator.interaction.atoms)
    let analysisSl1: Analysis = Analysis(sl1)
    let analysisSl2: Analysis = Analysis(sl2)

    let streamer: FileStreamer? = try? FileStreamer(fileName: "AOS_FeGd_25pct")

    while laser.currentTime < inputs.finalTime * 1E-12 {
      laser.advanceTemperaturesGaussian(method: "euler", Δt: Δt * 1E-12)
      laser.currentTime += Δt * 1E-12
      inputs.thermostat.T = laser.temperatures.electron
      for atom: Atom in integrator.interaction.atoms {
        atom.advanceMoments(
          method: IntegrationMethod.dllbRK4.rawValue, Δt: Δt, thermostat: inputs.thermostat)
      }

      let m: Vector3 = analysis.computeMagnetization()
      let m1: Vector3 = analysisSl1.computeMagnetization()
      let m2: Vector3 = analysisSl2.computeMagnetization()

      let line: String =
        "\(laser.currentTime)\t\(m1.z)\t\(m2.z)\t\(m.z)\t\(laser.computeInstantPower(time: laser.currentTime))\t\(laser.temperatures.electron)\t\(laser.temperatures.phonon)\t\(laser.temperatures.spin)"
      streamer?.writeLine(line)

      self.integrator.interaction.update()
    }
    streamer?.close()

  }

  /// Runs a free spin-dynamics evolution.
  ///
  /// Evolves the configured interaction for `inputs.finalTime` with step `inputs.Δt` and
  /// `inputs.integrationMethod`. Output is streamed to a file whose name encodes
  /// `inputs.initialTemperature`.
  ///
  /// `inputs.ΔT` and `inputs.finalTemperature` are ignored. `inputs.initialTemperature` is used
  /// only in the output file name.
  /// - Parameter inputs: The simulation inputs.
  public func runTimeDynamics(inputs: Inputs) {
    let method: String = inputs.integrationMethod.rawValue
    let T: Double = inputs.initialTemperature
    let fileName: String = "Dy_T_" + String(format: "%.0f", T) + "a_1e-2"
    let finalTime: Double = inputs.finalTime
    let Δt: Double = inputs.Δt
    let thermostat: Thermostat = inputs.thermostat

    integrator.evolve(
      finalTime: finalTime, Δt: Δt, method: method, fileName: fileName, thermostat: thermostat)
  }
}
