// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0 International License.
// To view a copy of this license, visit http://creativecommons.org/licenses/by-sa/4.0/ or send a
// letter to Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// Manages magnetic interactions between atoms.
///
/// Each interaction type can be configured through a field method (for example `zeemanField` or
/// `exchangeField`). Call `update()` to recompute all atom effective fields (`Atom.ω`) from the
/// currently configured interactions. Interaction configurations are Codable so that they can be
/// stored alongside simulation state.
public class Interaction: Codable {

  /// The atoms participating in the interactions.
  public var atoms: [Atom]

  /// Configuration of the Zeeman interaction.
  public struct Zeeman: Codable {
    /// Whether the Zeeman interaction has been configured and should be applied.
    var isComputed: Bool = false
    /// The Zeeman field axis.
    var axis: Vector3 = Vector3()
    /// The Zeeman field magnitude.
    var value: Double = Double()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case axis
      case value
    }
  }

  /// Configuration of the spin-transfer torque (STT) interaction.
  public struct SpinTransferTorque: Codable {
    /// Whether the spin-transfer torque has been configured and should be applied.
    var isComputed: Bool = false
    /// The spin polarization direction.
    var polarization: Vector3 = Vector3()
    /// The field-like torque amplitude.
    var fieldLikeAmplitude: Double = Double()
    /// The damping-like torque amplitude.
    var dampingLikeAmplitude: Double = Double()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case polarization
      case fieldLikeAmplitude
      case dampingLikeAmplitude
    }
  }

  /// Configuration of the Heisenberg exchange interaction.
  public struct Exchange: Codable {
    /// Whether the exchange interaction has been configured and should be applied.
    var isComputed: Bool = false
    /// The atom type identifier of the first exchange partner.
    var typeI: Int = Int()
    /// The atom type identifier of the second exchange partner.
    var typeJ: Int = Int()
    /// The exchange coupling strength.
    var value: Double = Double()
    /// The cutoff radius for exchange neighbors.
    var cutoffRadius: Double = Double()
    /// The boundary conditions used for neighbor distances.
    var boundaryConditions: BoundaryConditions = BoundaryConditions()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case typeI
      case typeJ
      case value
      case cutoffRadius
      case boundaryConditions
    }
  }

  /// Configuration of the Dzyaloshinskii-Moriya Interaction (DMI).
  public struct DMI: Codable {
    /// Whether the DMI field has been configured and should be applied.
    var isComputed: Bool = false
    /// The DMI coupling strength.
    var value: Double = Double()
    /// The atom type identifier of the first DMI partner.
    var typeI: Int = Int()
    /// The atom type identifier of the second DMI partner.
    var typeJ: Int = Int()
    /// The cutoff radius for DMI neighbors.
    var cutoffRadius: Double = Double()
    /// The boundary conditions used for neighbor distances.
    var boundaryConditions: BoundaryConditions = BoundaryConditions()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case value
      case typeI
      case typeJ
      case cutoffRadius
      case boundaryConditions
    }
  }

  /// Configuration of the Gilbert damping field.
  public struct Damping: Codable {
    /// Whether the damping field has been configured and should be applied.
    var isComputed: Bool = false
    /// The Gilbert damping parameter α.
    var α: Double = Double()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case α
    }
  }

  /// Configuration of the uniaxial anisotropy field.
  public struct Uniaxial: Codable {
    /// Whether the uniaxial anisotropy field has been configured and should be applied.
    var isComputed: Bool = false
    /// The anisotropy axis.
    var axis: Vector3 = Vector3()
    /// The anisotropy strength.
    var value: Double = Double()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case axis
      case value
    }
  }

  /// Configuration of the uniform demagnetizing field.
  public struct Demagnetizing: Codable {
    /// Whether the demagnetizing field has been configured and should be applied.
    var isComputed: Bool = false
    /// Demagnetizing factors whose components sum to 1.
    var n: Vector3 = Vector3()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case n
    }
  }

  /// Configuration of the stochastic (thermal) field.
  public struct Stochastic: Codable {
    /// Whether the stochastic field has been configured and should be applied.
    var isComputed: Bool = false
    /// The thermostat supplying temperature and damping parameters.
    var thermostat: Thermostat = Thermostat()
    /// The integration time step.
    var Δt: Double = Double()

    private enum CodingKeys: String, CodingKey {
      case isComputed = "computed"
      case thermostat
      case Δt
    }
  }

  /// Configuration of the Zeeman field.
  internal var zeemanConfig: Interaction.Zeeman = Zeeman()
  /// Configuration of the spin-transfer torque field.
  internal var spinTransferTorqueConfig: Interaction.SpinTransferTorque = SpinTransferTorque()
  /// Configuration of the exchange field.
  internal var exchangeConfig: Interaction.Exchange = Exchange()
  /// Configuration of the DMI field.
  internal var dmiConfig: Interaction.DMI = DMI()
  /// Configuration of the damping field.
  internal var dampingConfig: Interaction.Damping = Damping()
  /// Configuration of the uniaxial anisotropy field.
  internal var uniaxialConfig: Interaction.Uniaxial = Uniaxial()
  /// Configuration of the demagnetizing field.
  internal var demagnetizingConfig: Interaction.Demagnetizing = Demagnetizing()
  /// Configuration of the stochastic field.
  internal var stochasticConfig: Interaction.Stochastic = Stochastic()

  /// Caches neighbor indices for each atom to avoid recomputing pairwise distances.
  private var atomNeighbors: [[Int]] = []
  /// Caches the static field contribution for each atom.
  private var staticFields: [Vector3] = []
  /// Indicates that the neighbor list cache must be rebuilt.
  private var needsNeighborRebuild: Bool = true
  /// Indicates that the static field cache must be updated.
  private var needsStaticFieldUpdate: Bool = true

  private enum CodingKeys: String, CodingKey {
    case atoms
    case zeemanConfig
    case spinTransferTorqueConfig = "sttConfig"
    case exchangeConfig
    case dmiConfig
    case dampingConfig
    case uniaxialConfig
    case demagnetizingConfig = "demagConfig"
    case stochasticConfig
  }

  /// Creates an interaction manager for the provided atoms and resets each atom's angular
  /// frequency (`ω`) to zero.
  /// - Parameter atoms: The atoms to manage interactions for. Defaults to an empty array.
  public init(_ atoms: [Atom] = []) {
    self.atoms = atoms
    for atom: Atom in atoms {
      atom.ω = Vector3()
    }
  }

  /// Calculates distance between two atoms considering pbc.
  /// - Returns: A tuple containing the distance vector and its squared magnitude.
  private func periodicDistance(
    from posI: Vector3, to posJ: Vector3, boundaryConditions: BoundaryConditions
  ) -> (vector: Vector3, distSq: Double) {
    var d: Vector3 = posJ - posI
    if boundaryConditions.pbc.lowercased() == "on" {
      let box: Vector3 = boundaryConditions.boxSize
      d.x -= box.x * (d.x / box.x).rounded(.toNearestOrAwayFromZero)
      d.y -= box.y * (d.y / box.y).rounded(.toNearestOrAwayFromZero)
      d.z -= box.z * (d.z / box.z).rounded(.toNearestOrAwayFromZero)
    }
    return (d, d ° d)
  }

  /// Rebuilds neighbor lists for all atoms using the active cutoff radii.
  public func rebuildNeighborLists() {
    let count: Int = atoms.count
    atomNeighbors = Array(repeating: [], count: count)

    var maxCutoff: Double = 0
    if exchangeConfig.isComputed { maxCutoff = max(maxCutoff, exchangeConfig.cutoffRadius) }
    if dmiConfig.isComputed { maxCutoff = max(maxCutoff, dmiConfig.cutoffRadius) }

    let cutoffSq: Double = maxCutoff * maxCutoff
    guard cutoffSq > 0 else {
      needsNeighborRebuild = false
      return
    }

    let activeBoundaryConditions: BoundaryConditions =
      exchangeConfig.isComputed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions

    for i: Int in 0..<count {
      let posI: Vector3 = atoms[i].position
      for j: Int in (i + 1)..<count {
        let (_, distSq) = periodicDistance(
          from: posI, to: atoms[j].position, boundaryConditions: activeBoundaryConditions)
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
    let zComputed: Bool = zeemanConfig.isComputed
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
  /// - Parameter value: The Gilbert damping parameter.
  /// - Returns: This interaction instance for chaining.
  @discardableResult
  public func dampingField(_ value: Double) -> Interaction {
    let coeff: Double = 1.0 / (1.0 + value * value)
    for atom: Atom in self.atoms {
      let spin: Vector3 = atom.moments.spin
      let ω: Vector3 = atom.ω
      atom.ω = coeff * (ω + (value * (spin × ω)))
    }
    self.dampingConfig = Damping(isComputed: true, α: value)
    return self
  }

  /// Adds the demagnetizing field contribution to the effective field.
  /// - Parameter n: Demagnetizing factors whose components sum to 1.
  /// - Returns: This interaction instance for chaining.
  @discardableResult
  public func demagnetizingField(n: Vector3) -> Interaction {
    assert(
      abs(n.x + n.y + n.z - 1.0) < 1e-9, "Demagnetizing: the sum of the coefficients should be 1")
    // Apply demagnetizing field directly
    for atom: Atom in atoms {
      let spin: Vector3 = atom.moments.spin
      atom.ω = atom.ω - Vector3(x: n.x * spin.x, y: n.y * spin.y, z: n.z * spin.z)
    }
    self.demagnetizingConfig = Demagnetizing(isComputed: true, n: n)
    return self
  }

  /// Adds the exchange field contribution to the effective field.
  /// - Parameters:
  ///   - typeI: The first atom type identifier.
  ///   - typeJ: The second atom type identifier.
  ///   - value: The exchange coupling strength.
  ///   - cutoffRadius: The neighbor cutoff radius.
  ///   - boundaryConditions: The boundary conditions used for distances.
  /// - Returns: This interaction instance for chaining.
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

        let (_, distSq) = periodicDistance(
          from: posI, to: atomJ.position, boundaryConditions: boundaryConditions)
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
      isComputed: true, typeI: typeI, typeJ: typeJ, value: value, cutoffRadius: cutoffRadius,
      boundaryConditions: boundaryConditions)
    return self
  }

  /// Adds the Dzyaloshinskii-Moriya interaction (DMI) field contribution.
  /// - Parameters:
  ///   - typeI: The first atom type identifier.
  ///   - typeJ: The second atom type identifier.
  ///   - value: The DMI coupling strength.
  ///   - cutoffRadius: The neighbor cutoff radius.
  ///   - boundaryConditions: The boundary conditions used for distances.
  /// - Returns: This interaction instance for chaining.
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

        let (distVec, distSq) = periodicDistance(
          from: posI, to: atomJ.position, boundaryConditions: boundaryConditions)
        if distSq <= cutoffSq {
          let f2: Double = atomJ.g * muB
          let dist: Double = distSq.squareRoot()
          let spinI: Vector3 = atomI.moments.spin
          let spinJ: Vector3 = atomJ.moments.spin

          let sign: Double = isITypeI ? 1.0 : -1.0
          let dmiVector: Vector3 = (sign * value / dist) * distVec

          atomI.ω += ((gamma / f1) * (dmiVector × spinJ))
          atomJ.ω += ((gamma / f2) * (spinI × dmiVector))
        }
      }
    }

    self.dmiConfig = Interaction.DMI(
      isComputed: true, value: value, typeI: typeI, typeJ: typeJ, cutoffRadius: cutoffRadius,
      boundaryConditions: boundaryConditions)
    return self
  }

  /// Adds the uniaxial anisotropy field contribution to the effective field.
  /// - Parameters:
  ///   - axis: The anisotropy axis.
  ///   - value: The anisotropy strength.
  /// - Returns: This interaction instance for chaining.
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
    self.uniaxialConfig = Uniaxial(isComputed: true, axis: axis, value: value)
    return self
  }

  /// Adds the Zeeman field contribution to the effective field.
  /// - Parameters:
  ///   - axis: The Zeeman field axis.
  ///   - value: The Zeeman field magnitude.
  /// - Returns: This interaction instance for chaining.
  @discardableResult
  public func zeemanField(_ axis: Vector3, value: Double) -> Interaction {
    // Apply Zeeman field directly to each atom's effective field ω
    let gamma: Double = γ.value
    let contribution: Vector3 = (gamma * value) * axis
    for atom: Atom in atoms {
      atom.ω = atom.ω + contribution
    }
    self.zeemanConfig = Zeeman(isComputed: true, axis: axis, value: value)
    return self
  }

  /// Adds the spin-transfer torque (STT) term to the effective field.
  /// - Parameters:
  ///   - polarization: The spin polarization direction.
  ///   - fieldLikeAmplitude: The field-like torque amplitude.
  ///   - dampingLikeAmplitude: The damping-like torque amplitude.
  /// - Returns: This interaction instance for chaining.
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
    self.spinTransferTorqueConfig = SpinTransferTorque(
      isComputed: true, polarization: polarization, fieldLikeAmplitude: fieldLikeAmplitude,
      dampingLikeAmplitude: dampingLikeAmplitude)
    return self
  }

  /// Configures the stochastic thermal field.
  /// - Parameters:
  ///   - thermostat: The thermostat supplying temperature and damping parameters.
  ///   - Δt: The integration time step.
  /// - Returns: This interaction instance for chaining.
  @discardableResult
  public func stochasticField(thermostat: Thermostat, Δt: Double) -> Interaction {
    self.stochasticConfig = Stochastic(
      isComputed: true, thermostat: thermostat, Δt: Δt)
    return self
  }

  /// Internal helper to apply all local fields.
  private func applyLocalField(to atom: Atom, omega: inout Vector3) {
    let gamma: Double = γ.value
    let muB: Double = μ_B.value
    let spin: Vector3 = atom.moments.spin

    if zeemanConfig.isComputed {
      omega += ((gamma * zeemanConfig.value) * zeemanConfig.axis)
    }

    if uniaxialConfig.isComputed {
      let coeff: Double = (gamma * uniaxialConfig.value) / muB
      let factor: Double = (coeff / atom.g) * (spin ° uniaxialConfig.axis)
      omega += factor * uniaxialConfig.axis
    }

    if demagnetizingConfig.isComputed {
      let n: Vector3 = demagnetizingConfig.n
      omega -= Vector3(x: n.x * spin.x, y: n.y * spin.y, z: n.z * spin.z)
    }

    if spinTransferTorqueConfig.isComputed {
      let torque: Vector3 = spin × spinTransferTorqueConfig.polarization
      omega +=
        (spinTransferTorqueConfig.fieldLikeAmplitude * torque)
        + (spinTransferTorqueConfig.dampingLikeAmplitude * (spin × torque))
    }

    if stochasticConfig.isComputed {
      let c: Double =
        (2.0 * π * stochasticConfig.thermostat.α
        * stochasticConfig.thermostat.computeThermalCoefficient() / (ℏ.value * stochasticConfig.Δt))
        .squareRoot()
      omega +=
        (c
          * Vector3(
            x: Double.random(in: -1...1), y: Double.random(in: -1...1), z: Double.random(in: -1...1)
          ))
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
    if exchangeConfig.isComputed || dmiConfig.isComputed {
      let gamma: Double = γ.value
      let muB: Double = μ_B.value
      let activeBoundaryConditions: BoundaryConditions =
        exchangeConfig.isComputed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions

      let exchangeTypeI: Int = exchangeConfig.typeI
      let exchangeTypeJ: Int = exchangeConfig.typeJ
      let exchangePrefactor: Double = gamma * exchangeConfig.value
      let exchangeCutoffSq: Double = exchangeConfig.cutoffRadius * exchangeConfig.cutoffRadius

      let dmiTypeI: Int = dmiConfig.typeI
      let dmiTypeJ: Int = dmiConfig.typeJ
      let dmiValue: Double = dmiConfig.value
      let dmiCutoffSq: Double = dmiConfig.cutoffRadius * dmiConfig.cutoffRadius

      for i: Int in 0..<atoms.count {
        let atomI: Atom = atoms[i]
        let f1: Double = atomI.g * muB

        for j: Int in atomNeighbors[i] {
          guard j > i else { continue }
          let atomJ: Atom = atoms[j]
          let (distVec, distSq) = periodicDistance(
            from: atomI.position, to: atomJ.position, boundaryConditions: activeBoundaryConditions)

          if exchangeConfig.isComputed && distSq <= exchangeCutoffSq {
            if (atomI.type == exchangeTypeI && atomJ.type == exchangeTypeJ)
              || (atomI.type == exchangeTypeJ && atomJ.type == exchangeTypeI)
            {
              let f2: Double = atomJ.g * muB
              let spinI: Vector3 = atomI.moments.spin
              let spinJ: Vector3 = atomJ.moments.spin
              atomI.ω += ((exchangePrefactor / f1) * spinJ)
              atomJ.ω += ((exchangePrefactor / f2) * spinI)
            }
          }

          if dmiConfig.isComputed && distSq <= dmiCutoffSq {
            if (atomI.type == dmiTypeI && atomJ.type == dmiTypeJ)
              || (atomI.type == dmiTypeJ && atomJ.type == dmiTypeI)
            {
              let f2: Double = atomJ.g * muB
              let dist: Double = distSq.squareRoot()
              let spinI: Vector3 = atomI.moments.spin
              let spinJ: Vector3 = atomJ.moments.spin
              let sign: Double = atomI.type == dmiTypeI ? 1.0 : -1.0
              let dmiVector: Vector3 = (sign * dmiValue / dist) * distVec
              atomI.ω += ((gamma / f1) * (dmiVector × spinJ))
              atomJ.ω += ((gamma / f2) * (spinI × dmiVector))
            }
          }
        }
      }
    }

    // Step C (Damping)
    if dampingConfig.isComputed {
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
  /// - Parameter index: The index of the atom to update.
  public func update(index: Int) {
    if needsNeighborRebuild { rebuildNeighborLists() }
    if needsStaticFieldUpdate { updateStaticFields() }

    let atom: Atom = atoms[index]
    var omega: Vector3 = staticFields[index]
    applyLocalField(to: atom, omega: &omega)

    if exchangeConfig.isComputed || dmiConfig.isComputed {
      let gamma: Double = γ.value
      let muB: Double = μ_B.value
      let activeBoundaryConditions: BoundaryConditions =
        exchangeConfig.isComputed ? exchangeConfig.boundaryConditions : dmiConfig.boundaryConditions

      let exchangeTypeI: Int = exchangeConfig.typeI
      let exchangeTypeJ: Int = exchangeConfig.typeJ
      let exchangePrefactor: Double = gamma * exchangeConfig.value
      let exchangeCutoffSq: Double = exchangeConfig.cutoffRadius * exchangeConfig.cutoffRadius

      let dmiTypeI: Int = dmiConfig.typeI
      let dmiTypeJ: Int = dmiConfig.typeJ
      let dmiValue: Double = dmiConfig.value
      let dmiCutoffSq: Double = dmiConfig.cutoffRadius * dmiConfig.cutoffRadius

      let f1: Double = atom.g * muB

      for j: Int in atomNeighbors[index] {
        let atomJ: Atom = atoms[j]
        let (distVec, distSq) = periodicDistance(
          from: atom.position, to: atomJ.position, boundaryConditions: activeBoundaryConditions)

        if exchangeConfig.isComputed && distSq <= exchangeCutoffSq {
          if (atom.type == exchangeTypeI && atomJ.type == exchangeTypeJ)
            || (atom.type == exchangeTypeJ && atomJ.type == exchangeTypeI)
          {
            omega += ((exchangePrefactor / f1) * atomJ.moments.spin)
          }
        }

        if dmiConfig.isComputed && distSq <= dmiCutoffSq {
          if (atom.type == dmiTypeI && atomJ.type == dmiTypeJ)
            || (atom.type == dmiTypeJ && atomJ.type == dmiTypeI)
          {
            let dist: Double = distSq.squareRoot()
            let sign: Double = atom.type == dmiTypeI ? 1.0 : -1.0
            let dmiVector: Vector3 = (sign * dmiValue / dist) * distVec
            omega += ((gamma / f1) * (dmiVector × atomJ.moments.spin))
          }
        }
      }
    }

    if dampingConfig.isComputed {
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
