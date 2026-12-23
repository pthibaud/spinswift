/*
This work is licensed under the Creative Commons Attribution-ShareAlike 4.0 International License. To view a copy of this license, visit http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
*/
import Foundation

/// A class for managing interactions between the atoms
///
/// Interactions act between atoms.
/// - Author: Pascal Thibaudeau
/// - Date: 14/04/2023
/// - Update author: Mouad Fattouhi
/// - Updated: 01/09/2024
/// - Version: 0.1
public class Interaction: Codable {

  public var atoms: [Atom]

  public struct Zeeman: Codable {
    var computed: Bool = false
    var axis: Vector3 = Vector3()
    var value: Double = Double()
  }
  public struct SpinTransferTorque: Codable {
    /// true or false if the spin transfer torque is computed
    var computed: Bool = false
    var polarization: Vector3 = Vector3()
    var fieldLikeAmplitude: Double = Double()
    var dampingLikeAmplitude: Double = Double()
  }
  public struct Exchange: Codable {
    /// true or false if the exchange is computed
    var computed: Bool = false
    var typeI: Int = Int()
    var typeJ: Int = Int()
    var value: Double = Double()
    var cutoffRadius: Double = Double()
    var boundaryConditions: BoundaryConditions = BoundaryConditions()
  }
  /// Manages the Dzyaloshinskii-Moriya Interaction (DMI).
  public struct DMI: Codable {
    /// True if the DMI field is computed
    var computed: Bool = false
    var value: Double = Double()
    var typeI: Int = Int()
    var typeJ: Int = Int()
    var cutoffRadius: Double = Double()
    var boundaryConditions: BoundaryConditions = BoundaryConditions()
  }
  /// Manages the damping field.
  public struct Damping: Codable {
    /// True if the damping field is computed
    var computed: Bool = false
    var α: Double = Double()
  }
  /// Manages the uniaxial anisotropy field.
  public struct Uniaxial: Codable {
    /// True if the uniaxial anisotropy field is computed
    var computed: Bool = false
    var axis: Vector3 = Vector3()
    var value: Double = Double()
  }
  /// Manages the uniform demagnetizing field.
  public struct Demagnetizing: Codable {
    /// True if the uniform demagnetizing field is computed
    var computed: Bool = false
    /// 3 values such that n[1]+n[2]+n[3]=1
    var n: Vector3 = Vector3()
  }
  /// Manages the stochastic field (thermal field).
  public struct Stochastic: Codable {
    /// True if the stochastic (thermal) field is computed
    var computed: Bool = false
    var thermostat: Thermostat = Thermostat()
    var Δt: Double = Double()
  }

  internal var zeemanConfig: Interaction.Zeeman = Zeeman()
  internal var sttConfig: Interaction.SpinTransferTorque = SpinTransferTorque()
  internal var exchangeConfig: Interaction.Exchange = Exchange()
  internal var dmiConfig: Interaction.DMI = DMI()
  internal var dampingConfig: Interaction.Damping = Damping()
  internal var uniaxialConfig: Interaction.Uniaxial = Uniaxial()
  internal var demagConfig: Interaction.Demagnetizing = Demagnetizing()
  internal var stochasticConfig: Interaction.Stochastic = Stochastic()

  /// Caches for performance optimization
  private var atomNeighbors: [[Int]] = []
  private var staticFields: [Vector3] = []
  private var needsNeighborRebuild: Bool = true
  private var needsStaticFieldUpdate: Bool = true

  private enum CodingKeys: String, CodingKey {
    case atoms, zeemanConfig, sttConfig, exchangeConfig, dmiConfig, dampingConfig, uniaxialConfig,
      demagConfig, stochasticConfig
  }

  /// Initializes a new Interaction instance with the provided atoms.
  ///
  /// This initializer creates an interaction manager for a collection of atoms
  /// and resets the angular frequency (ω) vector to zero for all atoms.
  ///
  /// - Parameters:
  ///   - atoms: An array of atoms to manage interactions for. Defaults to an empty array.
  ///
  /// - Returns: A new Interaction instance.
  public init(_ atoms: [Atom] = []) {
    self.atoms = atoms
    for atom: Atom in atoms {
      atom.ω = Vector3()
    }
  }

  /// Calculates distance between two atoms considering PBC.
  /// - Returns: A tuple containing the distance vector and its squared magnitude.
  private func pbcDistance(from posI: Vector3, to posJ: Vector3, bcs: BoundaryConditions) -> (vector: Vector3, distSq: Double) {
    var d: Vector3 = posJ - posI
    if bcs.PBC.lowercased() == "on" {
      let box: Vector3 = bcs.BoxSize
      d.x -= box.x * (d.x / box.x).rounded(.toNearestOrAwayFromZero)
      d.y -= box.y * (d.y / box.y).rounded(.toNearestOrAwayFromZero)
      d.z -= box.z * (d.z / box.z).rounded(.toNearestOrAwayFromZero)
    }
    return (d, d ° d)
  }

  /// Rebuilds neighbor lists for all atoms based on cutoff radii.
  public func rebuildNeighborLists() {
    let count: Int = atoms.count
    atomNeighbors = Array(repeating: [], count: count)

    var maxCutoff: Double = 0
    if exchangeConfig.computed { maxCutoff = max(maxCutoff, exchangeConfig.cutoffRadius) }
    if dmiConfig.computed { maxCutoff = max(maxCutoff, dmiConfig.cutoffRadius) }

    let cutoffSq: Double = maxCutoff * maxCutoff
    guard cutoffSq > 0 else {
      needsNeighborRebuild = false
      return
    }

    let bcs: BoundaryConditions = exchangeConfig.computed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions

    for i: Int in 0..<count {
      let posI: Vector3 = atoms[i].position
      for j: Int in (i + 1)..<count {
        let (_, distSq) = pbcDistance(from: posI, to: atoms[j].position, bcs: bcs)
        if distSq <= cutoffSq {
          atomNeighbors[i].append(j)
          atomNeighbors[j].append(i)
        }
      }
    }
    needsNeighborRebuild = false
  }

  /// Updates cached static fields (Zeeman, STT polarization).
  private func updateStaticFields() {
    let count: Int = atoms.count
    staticFields = Array(repeating: Vector3(), count: count)

    let gamma: Double = γ.value
    let zComputed: Bool = zeemanConfig.computed
    let zCoeff: Double = gamma * zeemanConfig.value
    let zAxis: Vector3 = zeemanConfig.axis

    guard zComputed else {
      needsStaticFieldUpdate = false
      return
    }

    for i: Int in 0..<count {
      staticFields[i] = zCoeff * zAxis
    }
    needsStaticFieldUpdate = false
  }

  /// Applies Gilbert damping to the effective field acting on all atoms.
  @discardableResult
  public func dampingField(_ value: Double) -> Interaction {
    let coeff: Double = 1.0 / (1.0 + value * value)
    for atom: Atom in self.atoms {
      let spin: Vector3 = atom.moments.spin
      let ω: Vector3 = atom.ω
      atom.ω = coeff * (ω + (value * (spin × ω)))
    }
    self.dampingConfig = Damping(computed: true, α: value)
    return self
  }

  /// Adds the demagnetizing field contribution to the effective field.
  @discardableResult
  public func demagnetizingField(n: Vector3) -> Interaction {
    assert(abs(n.x + n.y + n.z - 1.0) < 1e-9, "Demagnetizing: the sum of the coefficients should be 1")
    // Apply demagnetizing field directly
    for atom: Atom in atoms {
      let spin: Vector3 = atom.moments.spin
      atom.ω = atom.ω - Vector3(x: n.x * spin.x, y: n.y * spin.y, z: n.z * spin.z)
    }
    self.demagConfig = Demagnetizing(computed: true, n: n)
    return self
  }

  /// Adds the exchange field contribution to the effective field.
  @discardableResult
  public func exchangeField(
    typeI: Int, typeJ: Int, value: Double, cutoffRadius: Double,
    boundaryConditions: BoundaryConditions
  ) -> Interaction {
    needsNeighborRebuild = true
    let atomCount: Int = atoms.count
    let gamma: Double = γ.value
    let muB: Double = μ_B.value
    let rValue: Double = gamma * value
    let cutoffSq: Double = cutoffRadius * cutoffRadius

    for i: Int in 0..<atomCount {
      let atomI: Atom = atoms[i]
      let isITypeI: Bool = atomI.type == typeI
      let isITypeJ: Bool = atomI.type == typeJ
      guard isITypeI || isITypeJ else { continue }

      let posI: Vector3 = atomI.position
      let f1: Double = atomI.g * muB

      for j: Int in (i + 1)..<atomCount {
        let atomJ: Atom = atoms[j]
        let isJTypeI: Bool = atomJ.type == typeI
        let isJTypeJ: Bool = atomJ.type == typeJ
        guard (isITypeI && isJTypeJ) || (isITypeJ && isJTypeI) else { continue }

        let (_, distSq) = pbcDistance(from: posI, to: atomJ.position, bcs: boundaryConditions)
        if distSq <= cutoffSq {
          let f2: Double = atomJ.g * muB
          let spinI: Vector3 = atomI.moments.spin
          let spinJ: Vector3 = atomJ.moments.spin

          atomI.ω += ((rValue / f1) * spinJ)
          atomJ.ω += ((rValue / f2) * spinI)
        }
      }
    }

    self.exchangeConfig = Interaction.Exchange(
      computed: true, typeI: typeI, typeJ: typeJ, value: value, cutoffRadius: cutoffRadius,
      boundaryConditions: boundaryConditions)
    return self
  }

  /// Adds the Dzyaloshinskii-Moriya Interaction (DMI) field contribution.
  @discardableResult
  public func dmiField(
    typeI: Int, typeJ: Int, value: Double, cutoffRadius: Double,
    boundaryConditions: BoundaryConditions
  ) -> Interaction {
    needsNeighborRebuild = true
    let atomCount: Int = atoms.count
    let gamma: Double = γ.value
    let muB: Double = μ_B.value
    let cutoffSq: Double = cutoffRadius * cutoffRadius

    for i: Int in 0..<atomCount {
      let atomI: Atom = atoms[i]
      let isITypeI: Bool = atomI.type == typeI
      let isITypeJ: Bool = atomI.type == typeJ
      guard isITypeI || isITypeJ else { continue }

      let posI: Vector3 = atomI.position
      let f1: Double = atomI.g * muB

      for j: Int in (i + 1)..<atomCount {
        let atomJ: Atom = atoms[j]
        let isJTypeI: Bool = atomJ.type == typeI
        let isJTypeJ: Bool = atomJ.type == typeJ
        guard (isITypeI && isJTypeJ) || (isITypeJ && isJTypeI) else { continue }

        let (distVec, distSq) = pbcDistance(from: posI, to: atomJ.position, bcs: boundaryConditions)
        if distSq <= cutoffSq {
          let f2: Double = atomJ.g * muB
          let dist: Double = distSq.squareRoot()
          let spinI: Vector3 = atomI.moments.spin
          let spinJ: Vector3 = atomJ.moments.spin

          let sign: Double = isITypeI ? 1.0 : -1.0
          let D_ij: Vector3 = (sign * value / dist) * distVec

          atomI.ω += ((gamma / f1) * (D_ij × spinJ))
          atomJ.ω += ((gamma / f2) * (spinI × D_ij))
        }
      }
    }

    self.dmiConfig = Interaction.DMI(
      computed: true, value: value, typeI: typeI, typeJ: typeJ, cutoffRadius: cutoffRadius,
      boundaryConditions: boundaryConditions)
    return self
  }

  /// Adds the uniaxial anisotropy field contribution to the effective field.
  @discardableResult
  public func uniaxialField(_ axis: Vector3, value: Double) -> Interaction {
    // Apply uniaxial anisotropy field directly
    let gamma: Double = γ.value
    let muB: Double = μ_B.value
    for atom: Atom in atoms {
      let coeff: Double = (gamma * value) / muB
      let factor: Double = (coeff / atom.g) * (atom.moments.spin ° axis)
      atom.ω += factor * axis
    }
    self.uniaxialConfig = Uniaxial(computed: true, axis: axis, value: value)
    return self
  }

  /// Adds the Zeeman field contribution to the effective field.
  @discardableResult
  public func zeemanField(_ axis: Vector3, value: Double) -> Interaction {
    // Apply Zeeman field directly to each atom's effective field ω
    let gamma: Double = γ.value
    let contribution: Vector3 = (gamma * value) * axis
    for atom: Atom in atoms {
      atom.ω = atom.ω + contribution
    }
    self.zeemanConfig = Zeeman(computed: true, axis: axis, value: value)
    return self
  }

  /// Adds the spin transfer torque (STT) term to the effective field.
  @discardableResult
  public func spinTransferTorqueField(
    polarization: Vector3, fieldLikeAmplitude: Double, dampingLikeAmplitude: Double
  ) -> Interaction {
    // Apply STT directly to each atom's ω
    for atom: Atom in atoms {
      let spin: Vector3 = atom.moments.spin
      let torque: Vector3 = spin × polarization
      atom.ω += (fieldLikeAmplitude * torque) + (dampingLikeAmplitude * (spin × torque))
    }
    self.sttConfig = SpinTransferTorque(
      computed: true, polarization: polarization, fieldLikeAmplitude: fieldLikeAmplitude,
      dampingLikeAmplitude: dampingLikeAmplitude)
    return self
  }

  @discardableResult
  public func stochasticField(thermostat: Thermostat, Δt: Double) -> Interaction {
    self.stochasticConfig = Stochastic(
      computed: true, thermostat: thermostat, Δt: Δt)
    return self
  }

  /// Internal helper to apply all local fields.
  private func applyLocalField(to atom: Atom, omega: inout Vector3) {
    let gamma: Double = γ.value
    let muB: Double = μ_B.value
    let spin: Vector3 = atom.moments.spin

    if zeemanConfig.computed {
      omega += ((gamma * zeemanConfig.value) * zeemanConfig.axis)
    }

    if uniaxialConfig.computed {
      let coeff: Double = (gamma * uniaxialConfig.value) / muB
      let factor: Double = (coeff / atom.g) * (spin ° uniaxialConfig.axis)
      omega += factor * uniaxialConfig.axis
    }

    if demagConfig.computed {
      let n: Vector3 = demagConfig.n
      omega -= Vector3(x: n.x * spin.x, y: n.y * spin.y, z: n.z * spin.z)
    }

    if sttConfig.computed {
      let torque: Vector3 = spin × sttConfig.polarization
      omega += (sttConfig.fieldLikeAmplitude * torque) + (sttConfig.dampingLikeAmplitude * (spin × torque))
    }

    if stochasticConfig.computed {
      let c: Double = (2.0 * π * stochasticConfig.thermostat.α * stochasticConfig.thermostat.computeThermalCoefficient() / (ℏ.value * stochasticConfig.Δt))
        .squareRoot()
      omega += (c * Vector3(x: Double.random(in: -1...1), y: Double.random(in: -1...1), z: Double.random(in: -1...1)))
    }
  }

  /// Updates all effective fields based on previously configured interactions.
  public func update() {
    if needsNeighborRebuild { rebuildNeighborLists() }
    if needsStaticFieldUpdate { updateStaticFields() }

    // Step A (Static/Local)
    for i: Int in 0..<atoms.count {
      var omega: Vector3 = staticFields[i]
      applyLocalField(to: atoms[i], omega: &omega)
      atoms[i].ω = omega
    }

    // Step B (Pairwise)
    if exchangeConfig.computed || dmiConfig.computed {
      let gamma: Double = γ.value
      let muB: Double = μ_B.value
      let bcs: BoundaryConditions = exchangeConfig.computed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions
      
      let typeI_E: Int = exchangeConfig.typeI
      let typeJ_E: Int = exchangeConfig.typeJ
      let rValue_E: Double = gamma * exchangeConfig.value
      let exchangeCutoffSq: Double = exchangeConfig.cutoffRadius * exchangeConfig.cutoffRadius

      let typeI_D: Int = dmiConfig.typeI
      let typeJ_D: Int = dmiConfig.typeJ
      let val_D: Double = dmiConfig.value
      let dmiCutoffSq: Double = dmiConfig.cutoffRadius * dmiConfig.cutoffRadius

      for i: Int in 0..<atoms.count {
        let atomI: Atom = atoms[i]
        let f1: Double = atomI.g * muB

        for j: Int in atomNeighbors[i] {
          guard j > i else { continue }
          let atomJ: Atom = atoms[j]
          let (distVec, distSq) = pbcDistance(from: atomI.position, to: atomJ.position, bcs: bcs)

          if exchangeConfig.computed && distSq <= exchangeCutoffSq {
            if (atomI.type == typeI_E && atomJ.type == typeJ_E) || (atomI.type == typeJ_E && atomJ.type == typeI_E) {
              let f2: Double = atomJ.g * muB
              let spinI: Vector3 = atomI.moments.spin
              let spinJ: Vector3 = atomJ.moments.spin
              atomI.ω += ((rValue_E / f1) * spinJ)
              atomJ.ω += ((rValue_E / f2) * spinI)
            }
          }

          if dmiConfig.computed && distSq <= dmiCutoffSq {
            if (atomI.type == typeI_D && atomJ.type == typeJ_D) || (atomI.type == typeJ_D && atomJ.type == typeI_D) {
              let f2: Double = atomJ.g * muB
              let dist: Double = distSq.squareRoot()
              let spinI: Vector3 = atomI.moments.spin
              let spinJ: Vector3 = atomJ.moments.spin
              let sign: Double = atomI.type == typeI_D ? 1.0 : -1.0
              let D_ij: Vector3 = (sign * val_D / dist) * distVec
              atomI.ω += ((gamma / f1) * (D_ij × spinJ))
              atomJ.ω += ((gamma / f2) * (spinI × D_ij))
            }
          }
        }
      }
    }

    // Step C (Damping)
    if dampingConfig.computed {
      dampingField(dampingConfig.α)
    }
  }

  /// Internal helper to apply all local fields in a single pass over atoms.
  private func applyLocalFields() {
    for atom: Atom in atoms {
      var omega: Vector3 = atom.ω
      applyLocalField(to: atom, omega: &omega)
      atom.ω = omega
    }
  }

  /// Updates the effective field for a specific atom using cached neighbors and static fields.
  public func update(index: Int) {
    if needsNeighborRebuild { rebuildNeighborLists() }
    if needsStaticFieldUpdate { updateStaticFields() }

    let atom: Atom = atoms[index]
    var omega: Vector3 = staticFields[index]
    applyLocalField(to: atom, omega: &omega)

    if exchangeConfig.computed || dmiConfig.computed {
      let gamma: Double = γ.value
      let muB: Double = μ_B.value
      let bcs: BoundaryConditions = exchangeConfig.computed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions
      
      let typeI_E: Int = exchangeConfig.typeI
      let typeJ_E: Int = exchangeConfig.typeJ
      let rValue_E: Double = gamma * exchangeConfig.value
      let exchangeCutoffSq: Double = exchangeConfig.cutoffRadius * exchangeConfig.cutoffRadius

      let typeI_D: Int = dmiConfig.typeI
      let typeJ_D: Int = dmiConfig.typeJ
      let val_D: Double = dmiConfig.value
      let dmiCutoffSq: Double = dmiConfig.cutoffRadius * dmiConfig.cutoffRadius

      let f1: Double = atom.g * muB
      
      for j: Int in atomNeighbors[index] {
        let atomJ: Atom = atoms[j]
        let (distVec, distSq) = pbcDistance(from: atom.position, to: atomJ.position, bcs: bcs)
 
        if exchangeConfig.computed && distSq <= exchangeCutoffSq {
          if (atom.type == typeI_E && atomJ.type == typeJ_E) || (atom.type == typeJ_E && atomJ.type == typeI_E) {
            omega += ((rValue_E / f1) * atomJ.moments.spin)
          }
        }
 
        if dmiConfig.computed && distSq <= dmiCutoffSq {
          if (atom.type == typeI_D && atomJ.type == typeJ_D) || (atom.type == typeJ_D && atomJ.type == typeI_D) {
            let dist: Double = distSq.squareRoot()
            let sign: Double = atom.type == typeI_D ? 1.0 : -1.0
            let D_ij: Vector3 = (sign * val_D / dist) * distVec
            omega += ((gamma / f1) * (D_ij × atomJ.moments.spin))
          }
        }
      }
    }

    if dampingConfig.computed {
      let alpha: Double = dampingConfig.α
      let coeff: Double = 1.0 / (1.0 + alpha * alpha)
      let spin: Vector3 = atom.moments.spin
      omega = coeff * (omega + (alpha * (spin × omega)))
    }
    atom.ω = omega
  }

  /// Serializes the Interaction instance to a JSON string.
  internal func jsonify() throws -> String {
    let data: Data = try JSONEncoder().encode(self)
    if let jsonString: String = String(data: data, encoding: .utf8) {
      return jsonString
    } else {
      throw SpinswiftError.encodingError("Failed to convert data to string")
    }
  }
}
