// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
/// Tools for analyzing a system of atoms.
///
/// Computes physical properties of spin systems:
/// energy, magnetization, torque, temperature, susceptibility.
class Analysis: Codable {

  /// The atoms to analyze.
  let atoms: [Atom]

  /// Creates an analysis for a collection of atoms.
  /// - Parameter atoms: The atoms to analyze. Defaults to empty array.
  init(_ atoms: [Atom]? = nil) {
    self.atoms = atoms ?? []
  }

  /// Computes the total energy of the system.
  ///
  /// Sums the dot product of angular velocity and spin moment for all atoms.
  ///
  /// - Returns: The total energy.
  internal func computeInstantEnergy() -> Double {
    atoms.reduce(0.0) { $0 + ($1.ω ° $1.moments.spin) }
  }

  /// Computes the magnetization vector.
  ///
  /// Averages the spin moments weighted by Lande factors.
  ///
  /// - Returns: The magnetization vector.
  internal func computeMagnetization() -> Vector3 {
    var m: Vector3 = Vector3()
    var totalG: Double = 0
    for atom in atoms {
      let g: Double = atom.g
      m += g * atom.moments.spin
      totalG += g
    }
    return totalG != 0 ? (1.0 / totalG) * m : Vector3()
  }

  /// Computes the average magnetization magnitude.
  ///
  /// Averages the spin moment lengths weighted by Lande factors.
  ///
  /// - Returns: The average magnetization length.
  internal func computeMagnetizationLength() -> Double {
    var magnitudeSum: Double = 0
    var totalG: Double = 0
    for atom: Atom in atoms {
      magnitudeSum += atom.g * atom.moments.spin.norm()
      totalG += atom.g
    }
    return totalG != 0 ? (1.0 / totalG) * magnitudeSum : 0
  }

  /// Computes magnetization vector and magnitude in one pass.
  ///
  /// - Returns: The magnetization vector and its average length.
  internal func computeMagnetizationSummary() -> (vector: Vector3, length: Double) {
    var vectorSum: Vector3 = Vector3()
    var magnitudeSum: Double = 0
    var totalG: Double = 0

    for atom: Atom in atoms {
      let g: Double = atom.g
      vectorSum += g * atom.moments.spin
      magnitudeSum += g * atom.moments.spin.norm()
      totalG += g
    }

    guard totalG != 0 else { return (Vector3(), 0) }
    let invG: Double = 1.0 / totalG
    return (invG * vectorSum, invG * magnitudeSum)
  }

  /// Computes the total torque on the system.
  ///
  /// Sums the cross product of angular velocity and spin for all atoms.
  ///
  /// - Returns: The total torque vector.
  internal func computeTorque() -> Vector3 {
    atoms.reduce(Vector3()) { $0 + ($1.ω × $1.moments.spin) }
  }

  /// Computes the spin temperature using the Nurdin and Schotte model.
  ///
  /// See: PhysRevE.61.3579
  ///
  /// - Parameter coefficient: The thermal scaling coefficient. Defaults to 2.0.
  /// - Returns: The spin temperature.
  internal func computeTemperature(coefficient: Double = 2.0) -> Double {
    let e: Double = computeInstantEnergy()
    let t: Vector3 = computeTorque()
    let t2: Double = t ° t
    return (t2 * ℏ.value) / (e * coefficient * k_B.value)
  }

  /// Computes the average susceptibility matrix.
  ///
  /// Derived from variance of spin moments: χ = <Σ_i - S_i ⊗ S_i> / N.
  ///
  /// - Returns: The average susceptibility matrix.
  internal func computeSusceptibility() -> Matrix3 {
    var χ: Matrix3 = Matrix3()
    var n: Double = 0
    for atom: Atom in atoms {
      guard let sigma: Matrix3 = atom.moments.sigma else { continue }
      let outerProduct: Matrix3 = atom.moments.spin ⊗ atom.moments.spin
      χ += sigma - outerProduct
      n += 1
    }
    return n != 0 ? (1 / n) * χ : Matrix3()
  }

  /// Computes the average cumulant matrix.
  ///
  /// Σ = <sigma_i> / N.
  ///
  /// - Returns: The average cumulant matrix.
  internal func computeCumulant() -> Matrix3 {
    var Σ: Matrix3 = Matrix3()
    var n: Double = 0
    for atom: Atom in atoms {
      guard let sigma: Matrix3 = atom.moments.sigma else { continue }
      Σ += sigma
      n += 1
    }
    return n != 0 ? (1 / n) * Σ : Matrix3()
  }

  /// Computes all analysis values in one pass.
  ///
  /// - Returns: A tuple with energy, torque, magnetization, susceptibility, and cumulant.
  internal func computeFullAnalysis() -> (
    energy: Double,
    torque: Vector3,
    magnetization: Vector3,
    magnetizationLength: Double,
    susceptibility: Matrix3,
    cumulant: Matrix3
  ) {
    var energy: Double = 0
    var torque: Vector3 = Vector3()
    var magnetizationVector: Vector3 = Vector3()
    var magnitudeSum: Double = 0
    var totalG: Double = 0
    var χ: Matrix3 = Matrix3()
    var Σ: Matrix3 = Matrix3()
    var n: Double = 0

    for atom: Atom in atoms {
      let ω: Vector3 = atom.ω
      let spin: Vector3 = atom.moments.spin
      let g: Double = atom.g

      energy += ω ° spin
      torque += ω × spin

      magnetizationVector += g * spin
      magnitudeSum += g * spin.norm()
      totalG += g

      guard let sigma: Matrix3 = atom.moments.sigma else { continue }
      let outerProduct: Matrix3 = spin ⊗ spin
      χ += sigma - outerProduct
      Σ += sigma
      n += 1
    }

    let magnetization: Vector3
    let magnetizationLength: Double
    if totalG != 0 {
      let invG: Double = 1.0 / totalG
      magnetization = invG * magnetizationVector
      magnetizationLength = invG * magnitudeSum
    } else {
      magnetization = Vector3()
      magnetizationLength = 0
    }

    let susceptibility: Matrix3 = n != 0 ? (1 / n) * χ : Matrix3()
    let cumulant: Matrix3 = n != 0 ? (1 / n) * Σ : Matrix3()

    return (
      energy: energy,
      torque: torque,
      magnetization: magnetization,
      magnetizationLength: magnetizationLength,
      susceptibility: susceptibility,
      cumulant: cumulant
    )
  }
}
