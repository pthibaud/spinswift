// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// A class representing an atom with magnetic properties and spin dynamics.
///
/// This class manages the physical properties of an atom, including its position,
/// Landé factor, and spin moments. It provides methods for calculating the time evolution
/// of these moments using various integration schemes.
///
public class Atom: Codable {
  /// Pre-allocated identity matrix for rightHandSide() computations.
  private static let identityMatrix: Matrix3 = Matrix3(fill: "identity")

  /// The name of the atomic species (e.g., "Fe", "Ni").
  public var name: String
  /// An identifier for the atomic type.
  public var type: Int
  /// The Landé factor of the atom (in units of Bohr magnetons).
  public var g: Double
  /// The Cartesian position of the atom in space.
  public var position: Vector3
  /// The atomic pulsation vector (field-like term).
  public var ω: Vector3
  /// The statistical moments of the spin.
  /// - `spin`: The first moment (average spin vector <S>).
  /// - `sigma`: The optional second moment (statistical cumulant <S*S>).
  public var moments: Moments

  /// A structure representing the first and second moments of spin dynamics.
  public struct Moments: Codable {
    /// A copy-on-write box for optional cumulant-matrix storage.
    private final class SigmaBox {
      /// The stored cumulant matrix.
      var value: Matrix3

      /// Creates a box containing the specified matrix.
      /// - Parameter value: The matrix to store.
      init(_ value: Matrix3) {
        self.value = value
      }
    }

    /// The average spin vector <S>.
    public var spin: Vector3

    /// Backing storage for the optional cumulant matrix.
    private var sigmaStorage: SigmaBox?

    /// The optional statistical cumulant matrix <S*S>.
    ///
    /// `sigma` is boxed so moments without a second moment store only a pointer
    /// instead of a full inline `Matrix3`.
    public var sigma: Matrix3? {
      get { sigmaStorage?.value }
      set {
        guard let newValue: Matrix3 = newValue else {
          sigmaStorage = nil
          return
        }
        guard var storage: SigmaBox = sigmaStorage else {
          sigmaStorage = SigmaBox(newValue)
          return
        }
        sigmaStorage = nil
        if isKnownUniquelyReferenced(&storage) {
          storage.value = newValue
        } else {
          storage = SigmaBox(newValue)
        }
        sigmaStorage = storage
      }
    }

    /// Initializes the moments with an optional cumulant matrix.
    /// - Parameters:
    ///   - spin: The average spin vector.
    ///   - sigma: The statistical cumulant matrix, or `nil` to omit it.
    public init(spin: Vector3 = Vector3(), sigma: Matrix3? = nil) {
      self.spin = spin
      self.sigmaStorage = sigma.map { SigmaBox($0) }
    }

    private enum CodingKeys: String, CodingKey {
      case spin, sigma
    }

    /// Creates moments by decoding a spin vector and optional cumulant matrix.
    /// - Parameter decoder: The decoder to read from.
    /// - Throws: An error if decoding fails.
    public init(from decoder: Decoder) throws {
      let container: KeyedDecodingContainer<CodingKeys> = try decoder.container(
        keyedBy: CodingKeys.self)
      self.spin = try container.decode(Vector3.self, forKey: .spin)
      let sigma: Matrix3? = try container.decodeIfPresent(Matrix3.self, forKey: .sigma)
      self.sigmaStorage = sigma.map { SigmaBox($0) }
    }

    /// Encodes the spin vector and, when present, the cumulant matrix.
    /// - Parameter encoder: The encoder to write to.
    /// - Throws: An error if encoding fails.
    public func encode(to encoder: Encoder) throws {
      var container: KeyedEncodingContainer<CodingKeys> = encoder.container(
        keyedBy: CodingKeys.self)
      try container.encode(spin, forKey: .spin)
      try container.encodeIfPresent(sigma, forKey: .sigma)
    }

    /// Adds two sets of moments.
    ///
    /// The resulting `sigma` is present only when both operands provide one.
    /// - Parameters:
    ///   - a: The first moments.
    ///   - b: The second moments.
    /// - Returns: The summed moments.
    static func + (a: Moments, b: Moments) -> Moments {
      guard let aSigma: Matrix3 = a.sigma, let bSigma: Matrix3 = b.sigma else {
        return Moments(spin: a.spin + b.spin)
      }
      return Moments(spin: a.spin + b.spin, sigma: aSigma + bSigma)
    }

    /// Adds a set of moments to another in-place.
    ///
    /// `a.sigma` is cleared when either operand lacks a cumulant matrix.
    /// - Parameters:
    ///   - a: The moments to update.
    ///   - b: The moments to add.
    static func += (a: inout Moments, b: Moments) {
      a.spin += b.spin
      guard let aSigma: Matrix3 = a.sigma, let bSigma: Matrix3 = b.sigma else {
        a.sigma = nil
        return
      }
      a.sigma = aSigma + bSigma
    }

    /// Scales a set of moments by a scalar value.
    ///
    /// An absent `sigma` remains absent.
    /// - Parameters:
    ///   - a: The scalar factor.
    ///   - b: The moments to scale.
    /// - Returns: The scaled moments.
    static func * (a: Double, b: Moments) -> Moments {
      guard let bSigma: Matrix3 = b.sigma else {
        return Moments(spin: a * b.spin)
      }
      return Moments(spin: a * b.spin, sigma: a * bSigma)
    }
  }

  /// Initializes a new atom with specified properties.
  /// - Parameters:
  ///   - name: The name of the atom.
  ///   - type: The type identifier.
  ///   - position: The Cartesian position.
  ///   - ω: The initial pulsation vector.
  ///   - moments: The initial spin moments.
  ///   - g: The Landé factor (must be positive or zero).
  public init(
    name: String = String(), type: Int = Int(), position: Vector3 = Vector3(),
    ω: Vector3 = Vector3(), moments: Moments = Moments(), g: Double = Double()
  ) {
    self.name = name
    self.type = type
    self.position = position
    self.ω = ω
    guard g >= 0 else { fatalError("g factor must be positive or zero!") }
    self.g = g
    self.moments = moments
  }

  /// Computes the right-hand side of the coupled first- and second-moment dynamics.
  ///
  /// The temperature and damping parameter are read from `thermostat`. If
  /// `moments.sigma` is absent, a zero second moment is used for the calculation.
  ///
  /// - Parameters:
  ///   - moments: The current first and second spin moments.
  ///   - thermostat: The thermostat providing temperature, damping, and thermal coefficient.
  /// - Returns: The time derivatives of the spin vector and second-moment matrix.
  internal func rightHandSide(
    moments: Moments, thermostat: Thermostat
  ) -> Moments {
    let α: Double = thermostat.α
    let c: Double = 1 / (1 + (α * α))
    let n: Double = g * μ_B.value
    let diffusion: Double =
      γ.value * (α / n) * thermostat.computeThermalCoefficient()
    let spin: Vector3 = moments.spin
    let Σ: Matrix3 = moments.sigma ?? Matrix3()
    let traceOfΣ: Double = Σ.trace()
    let transposeOfΣ: Matrix3 = Σ.transpose()
    let Γ: Matrix3 = spin ⊗ spin
    let fieldSpinOuter: Matrix3 = ω ⊗ spin
    let identity: Matrix3 = Atom.identityMatrix

    var a1: Matrix3 = (traceOfΣ * fieldSpinOuter) - (transposeOfΣ * fieldSpinOuter)
    a1 += (fieldSpinOuter * transposeOfΣ) - (fieldSpinOuter.trace() * transposeOfΣ)
    a1 += (fieldSpinOuter - fieldSpinOuter.transpose()) * transposeOfΣ
    a1 -= 2 * ((Γ.trace() * fieldSpinOuter) - (Γ.transpose() * fieldSpinOuter))
    let m1: Matrix3 = (ω × transposeOfΣ) + (α * a1)
    let m2: Matrix3 = (2 * traceOfΣ * identity) - (3 * (Σ + transposeOfΣ))

    return Moments(
      spin:
        c
        * ((ω × spin) + ((α * traceOfΣ * ω) - (α * transposeOfΣ * ω))
          - (2 * diffusion * c * spin)),
      sigma: c * (m1 + (diffusion * c * m2) + m1.transpose())
    )
  }

  /// Ensures that a second moment exists before a dLLB integration step.
  private func ensureSigma() {
    if moments.sigma == nil {
      moments.sigma = Matrix3()
    }
  }

  /// Advances the atomic moments by one step using the requested integration scheme.
  ///
  /// Supported method names are `"llg_euler"`, `"llg_symplectic"`, `"llg_symplectic_full"`,
  /// `"dllb_euler"`, and `"dllb_rk4"`. Method matching is case-insensitive; unknown names leave
  /// `moments` unchanged. LLG methods leave an absent `sigma` untouched, while dLLB methods
  /// lazily initialize a zero second moment when `sigma` is absent.
  /// - Parameters:
  ///   - method: The integration scheme name.
  ///   - Δt: The time step.
  ///   - thermostat: The thermostat supplying temperature, damping, and thermal noise.
  internal func advanceMoments(
    method: String,
    Δt: Double,
    thermostat: Thermostat = Thermostat()
  ) {
    switch method.lowercased() {
    case "llg_euler":
      self.moments.spin += Δt * (ω × self.moments.spin)
      self.moments.spin.normalize()
    case "llg_symplectic":
      let ω2: Double = ω ° ω
      let c: Double = 0.25 * Δt * Δt
      let c2: Double = 1.0 / (1.0 + c * ω2)
      let cross: Vector3 = Δt * (ω × self.moments.spin)
      let s1: Vector3 = c * ((2.0 * (ω ° self.moments.spin)) * ω - ω2 * self.moments.spin)
      self.moments.spin = c2 * (self.moments.spin + s1 + cross)
    case "llg_symplectic_full":
      let n: Double = ω.norm()
      let Ω: Vector3 = (1.0 / n) * ω
      let ξ: Double = n * Δt
      let χ: Double = Ω ° self.moments.spin
      let sinξ: Double = sin(ξ)
      let cosξ: Double = cos(ξ)
      self.moments.spin =
        cosξ * self.moments.spin + sinξ * (Ω × self.moments.spin) + (χ * (1.0 - cosξ)) * Ω
    case "dllb_euler":
      ensureSigma()
      self.moments +=
        Δt * rightHandSide(moments: self.moments, thermostat: thermostat)
    case "dllb_rk4":
      ensureSigma()
      let k1: Atom.Moments = rightHandSide(moments: self.moments, thermostat: thermostat)
      let k2: Atom.Moments = rightHandSide(
        moments: self.moments + 0.5 * Δt * k1, thermostat: thermostat
      )
      let k3: Atom.Moments = rightHandSide(
        moments: self.moments + 0.5 * Δt * k2, thermostat: thermostat
      )
      let k4: Atom.Moments = rightHandSide(
        moments: self.moments + Δt * k3, thermostat: thermostat)
      self.moments += (Δt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    default: break
    }
  }
  /// Serializes the atom into a JSON string.
  /// - Returns: A JSON string representation of the atom.
  /// - Throws: An error if encoding fails.
  internal func jsonify() throws -> String {
    let data: Data = try JSONEncoder().encode(self)
    if let jsonString: String = String(data: data, encoding: .utf8) {
      return jsonString
    } else {
      throw SpinswiftError.encodingError("Failed to convert data to JSON string")
    }
  }
}
