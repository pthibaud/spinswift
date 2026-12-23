// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0 International License.
// To view a copy of this license, visit http://creativecommons.org/licenses/by-sa/4.0/ or send a
// letter to Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// Runs built-in spin-dynamics simulation programs.
///
/// The available program identifiers are:
/// - `"curie_temperature"`: sweeps temperature to compute magnetization and susceptibility.
/// - `"optical_pulse"`: simulates laser pulse excitation with the two-temperature model.
/// - `"time_dynamics"`: evolves spins over time under the configured interactions.
/// - `"paramagnetic_spins"`: recognized but currently performs no simulation.
/// - `"macrospin"`: listed in the help output but not implemented.
public class SimulationProgram: Codable {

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
  public struct Inputs: Codable {
    /// The spin-integration method name.
    public var method: String
    /// The initial temperature in kelvin.
    public var initialTemperature: Double
    /// The temperature increment used by the Curie-temperature sweep.
    public var ΔT: Double
    /// The final temperature in kelvin.
    public var finalTemperature: Double
    /// The simulation duration in picoseconds.
    public var finalTime: Double
    /// The integration time step.
    public var Δt: Double
    /// The thermostat model.
    public var thermostat: Thermostat

    /// Creates simulation inputs.
    ///
    /// Every parameter defaults to an empty value (`String()` or `Double()`). Passing `nil`
    /// explicitly traps at initialization.
    /// - Parameters:
    ///   - method: The spin-integration method name.
    ///   - initialTemperature: The initial temperature in kelvin.
    ///   - ΔT: The temperature increment.
    ///   - finalTemperature: The final temperature in kelvin.
    ///   - Δt: The integration time step.
    ///   - finalTime: The simulation duration in picoseconds.
    ///   - thermostat: The thermostat model.
    public init(
      method: String? = String(),
      initialTemperature: Double? = Double(),
      ΔT: Double? = Double(), finalTemperature: Double? = Double(),
      Δt: Double? = Double(), finalTime: Double? = Double(),
      thermostat: Thermostat? = Thermostat()
    ) {
      self.method = method!
      self.initialTemperature = initialTemperature!
      self.ΔT = ΔT!
      self.finalTemperature = finalTemperature!
      self.Δt = Δt!
      self.finalTime = finalTime!
      self.thermostat = thermostat!
    }
  }

  /// Dispatches to a built-in simulation program by name.
  ///
  /// Program identifiers are matched case-insensitively. Unknown identifiers print the list of
  /// supported names. `"paramagnetic_spins"` is accepted but does nothing.
  /// - Parameters:
  ///   - program: The program identifier, or `nil` to print the available programs.
  ///   - inputs: The simulation inputs.
  public func simulate(program: String? = nil, inputs: Inputs) {
    switch program?.lowercased() {
    case "curie_temperature"?:
      self.curieTemperature(inputs: inputs)
    case "optical_pulse"?:
      self.opticalPulse(inputs: inputs)
    case "time_dynamics"?:
      self.timeDynamics(inputs: inputs)
    case "paramagnetic_spins"?: break
    default:
      print(
        "Program not found. Choose one of the available programs:\ncurie_temperature\noptical_pulse\ntime_dynamics\nparamagnetic_spins\nmacrospin"
      )
    }
  }

  /// Runs the Curie-temperature sweep.
  ///
  /// Sweeps temperature from `inputs.initialTemperature` to `inputs.finalTemperature` in steps of
  /// `inputs.ΔT`, evolves spin dynamics with fixed `"dllb_rk4"` integration, and streams
  /// temperature, magnetization, and susceptibility columns to `Output_CurieTemp.dat`.
  /// - Parameter inputs: The simulation inputs.
  public func curieTemperature(inputs: Inputs) {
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
        finalTime: finalTime, Δt: Δt, method: "dllb_rk4", fileName: fileName, thermostat: thermostat
      )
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
  /// the atom moments with the `"dllb_rk4"` method. Results are streamed to
  /// `AOS_FeGd_25pct.dat`.
  /// - Parameter inputs: The simulation inputs.
  public func opticalPulse(inputs: Inputs) {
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
          method: "dllb_rk4", Δt: Δt, thermostat: inputs.thermostat)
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
  /// Evolves the configured interaction for `inputs.finalTime` with step `inputs.Δt` and the
  /// requested integration method. Output is streamed to a file whose name encodes the initial
  /// temperature.
  /// - Parameter inputs: The simulation inputs.
  public func timeDynamics(inputs: Inputs) {
    let method: String = inputs.method
    let T: Double = inputs.initialTemperature
    let fileName: String = "Dy_T_" + String(format: "%.0f", T) + "a_1e-2"
    let finalTime: Double = inputs.finalTime
    let Δt: Double = inputs.Δt
    let thermostat: Thermostat = inputs.thermostat

    integrator.evolve(
      finalTime: finalTime, Δt: Δt, method: method, fileName: fileName, thermostat: thermostat)
  }
}
