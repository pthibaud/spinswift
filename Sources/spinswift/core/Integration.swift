// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// Integrates the dynamics of a spin system.
///
/// Evolves a collection of atoms over time using the interactions and thermal effects
/// configured in an `Interaction` object.
public class Integrator: Codable {

  /// The interaction object containing the atoms and their magnetic environments.
  public var interaction: Interaction

  /// Creates an integrator for an interaction model.
  /// - Parameter interaction: The interaction model to evolve. Defaults to a new `Interaction`.
  public init(_ interaction: Interaction = Interaction()) {
    self.interaction = interaction
  }

  /// Evolves the spin system over time using a specified integration method.
  ///
  /// This method performs a standard time-stepping loop, updating the moments of each atom
  /// and recording the total magnetization at each step.
  ///
  /// - Parameters:
  ///   - finalTime: The total duration of the simulation.
  ///   - Δt: The time step for each integration increment.
  ///   - method: The integration algorithm to use (e.g., "euler", "rk4").
  ///   - fileName: The filename to save the simulation results, or "NoFile" to skip saving.
  ///   - thermostat: The thermostat model to handle thermal fluctuations.
  public func evolve(
    finalTime: Double, Δt: Double, method: String, fileName: String, thermostat: Thermostat
  ) {
    var currentTime: Double = 0.0
    let analysis: Analysis = Analysis(interaction.atoms)

    // Initialize streamer if a filename is provided
    var streamer: FileStreamer? = nil
    if fileName != "NoFile" {
      streamer = try? FileStreamer(fileName: fileName)
    }

    while currentTime < finalTime {
      for a: Atom in interaction.atoms {
        a.advanceMoments(method: method, Δt: Δt, thermostat: thermostat)
      }

      let summary: (vector: Vector3, length: Double) = analysis.computeMagnetizationSummary()
      let magnetizationVector: Vector3 = summary.vector
      let magnetizationNorm: Double = summary.length

      if let streamer: FileStreamer = streamer {
        let line: String =
          "\(currentTime) \(magnetizationVector.x) \(magnetizationVector.y) \(magnetizationVector.z) \(magnetizationNorm)"
        streamer.writeLine(line)
      }

      self.interaction.update()
      currentTime += Δt
    }

    streamer?.close()
  }

  /// Advances the dynamics of a collection of spins using symplectic splitting.
  ///
  /// This method uses a second-order symmetric splitting algorithm to maintain energy conservation
  /// for long-term integration of the spin dynamics. It handles field recalculations at each step.
  ///
  /// - Parameters:
  ///   - finalTime: The total time for the integration.
  ///   - Δt: The time step.
  ///   - method: The integration method for the moments (e.g., "llg_symplectic").
  ///   - fileName: Filename for the output data, or "NoFile" to skip saving.
  ///   - thermostat: The thermostat model for thermal noise.
  public func evolveSymplectic(
    finalTime: Double, Δt: Double, method: String, fileName: String, thermostat: Thermostat
  ) {
    var currentTime: Double = 0.0
    let analysis: Analysis = Analysis(interaction.atoms)

    // Initialize streamer if a filename is provided
    var streamer: FileStreamer? = nil
    if fileName != "NoFile" {
      streamer = try? FileStreamer(fileName: fileName)
    }

    while currentTime < finalTime {
      for i: Int in 0..<(interaction.atoms.count - 1) {
        interaction.update(index: i)
        interaction.atoms[i].advanceMoments(method: method, Δt: 0.5 * Δt, thermostat: thermostat)
      }
      interaction.update(index: interaction.atoms.count - 1)
      interaction.atoms[interaction.atoms.count - 1].advanceMoments(
        method: method, Δt: Δt, thermostat: thermostat)
      for i: Int in stride(from: interaction.atoms.count - 2, through: 0, by: -1) {
        interaction.update(index: i)
        interaction.atoms[i].advanceMoments(method: method, Δt: 0.5 * Δt, thermostat: thermostat)
      }

      let summary: (vector: Vector3, length: Double) = analysis.computeMagnetizationSummary()
      let magnetizationVector: Vector3 = summary.vector
      let magnetizationNorm: Double = summary.length

      if let streamer: FileStreamer = streamer {
        let line: String =
          "\(currentTime) \(magnetizationVector.x) \(magnetizationVector.y) \(magnetizationVector.z) \(magnetizationNorm)"
        streamer.writeLine(line)
      }

      currentTime += Δt
    }

    streamer?.close()
  }

  private enum CodingKeys: String, CodingKey {
    case interaction = "h"
  }

  /// Serializes the `Integrator` object into a JSON string.
  /// - Returns: A JSON-encoded string representation of the object.
  /// - Throws: An error if encoding fails.
  internal func jsonify() throws -> String {
    let data: Data = try JSONEncoder().encode(self)
    if let jsonString: String = String(data: data, encoding: .utf8) {
      return jsonString
    } else {
      throw SpinswiftError.encodingError("Failed to convert data to string")
    }
  }
}
