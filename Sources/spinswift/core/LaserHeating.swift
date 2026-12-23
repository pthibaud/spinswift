// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0 International License.
// To view a copy of this license, visit http://creativecommons.org/licenses/by-sa/4.0/ or send a
// letter to Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

/// Models laser excitation and the resulting electron, phonon, and spin temperatures.
///
/// Laser excitation is described by a pulse (`Pulse`) and a two-temperature model (`TTM`).
/// The instance tracks the current simulation time and the coupled temperatures of the
/// electron, phonon, and spin subsystems.
class LaserExcitation: Codable {

  /// The coupled electron, phonon, and spin temperatures.
  struct Temperatures: Codable {
    /// The electron temperature in kelvin.
    var electron: Double
    /// The phonon (lattice) temperature in kelvin.
    var phonon: Double
    /// The spin temperature in kelvin.
    var spin: Double

    /// Creates a set of subsystem temperatures.
    /// - Parameters:
    ///   - electron: The electron temperature in kelvin.
    ///   - phonon: The phonon temperature in kelvin.
    ///   - spin: The spin temperature in kelvin.
    init(electron: Double? = Double(), phonon: Double? = Double(), spin: Double? = Double()) {
      self.electron = electron!
      self.phonon = phonon!
      self.spin = spin!
    }

    private enum CodingKeys: String, CodingKey {
      case electron = "Electron"
      case phonon = "Phonon"
      case spin = "Spin"
    }

    /// Adds two sets of temperatures component-wise.
    /// - Parameters:
    ///   - a: The first set of temperatures.
    ///   - b: The second set of temperatures.
    /// - Returns: The component-wise sum of `a` and `b`.
    static func + (a: Temperatures, b: Temperatures) -> Temperatures {
      return Temperatures(
        electron: (a.electron + b.electron), phonon: (a.phonon + b.phonon), spin: (a.spin + b.spin))
    }

    /// Adds another set of temperatures to this value in place.
    /// - Parameters:
    ///   - a: The value to update.
    ///   - b: The temperatures to add.
    static func += (a: inout Temperatures, b: Temperatures) {
      var result: Temperatures = Temperatures()
      result = a + b
      a = result
    }

    /// Scales all temperatures by a scalar factor.
    /// - Parameters:
    ///   - a: The scalar factor.
    ///   - b: The temperatures to scale.
    /// - Returns: A new set of scaled temperatures.
    static func * (a: Double, b: Temperatures) -> Temperatures {
      return Temperatures(electron: a * (b.electron), phonon: a * (b.phonon), spin: a * (b.spin))
    }
  }

  /// Describes the temporal shape of a laser pulse.
  struct Pulse: Codable {
    /// The pulse shape name (for example, `"Gaussian"`).
    var form: String
    /// The pulse fluence.
    var fluence: Double
    /// The pulse duration.
    var duration: Double
    /// The pulse delay.
    var delay: Double

    /// Creates a laser pulse description.
    /// - Parameters:
    ///   - form: The pulse shape name. Defaults to `"Gaussian"`.
    ///   - fluence: The pulse fluence.
    ///   - duration: The pulse duration.
    ///   - delay: The pulse delay.
    init(
      form: String? = "Gaussian", fluence: Double? = Double(), duration: Double? = Double(),
      delay: Double? = Double()
    ) {
      self.form = form!
      self.fluence = fluence!
      self.duration = duration!
      self.delay = delay!
    }

    private enum CodingKeys: String, CodingKey {
      case form = "Form"
      case fluence = "Fluence"
      case duration = "Duration"
      case delay = "Delay"
    }
  }

  /// Parameters of the two-temperature model (TTM).
  struct TTM: Codable {

    /// The heat capacities of the electron, phonon, and spin subsystems.
    typealias HeatCapacity = Temperatures

    /// Coupling strengths between the electron, phonon, and spin subsystems.
    struct Coupling: Codable {
      /// The electron-phonon coupling strength.
      var electronPhonon: Double
      /// The electron-spin coupling strength.
      var electronSpin: Double
      /// The phonon-spin coupling strength.
      var phononSpin: Double

      /// Creates a coupling configuration.
      /// - Parameters:
      ///   - electronPhonon: The electron-phonon coupling strength.
      ///   - electronSpin: The electron-spin coupling strength.
      ///   - phononSpin: The phonon-spin coupling strength.
      init(
        electronPhonon: Double? = Double(), electronSpin: Double? = Double(),
        phononSpin: Double? = Double()
      ) {
        self.electronPhonon = electronPhonon!
        self.electronSpin = electronSpin!
        self.phononSpin = phononSpin!
      }

      private enum CodingKeys: String, CodingKey {
        case electronPhonon = "ElectronPhonon"
        case electronSpin = "ElectronSpin"
        case phononSpin = "PhononSpin"
      }
    }

    /// The effective thickness of the heated layer.
    var effectiveThickness: Double
    /// The initial temperature in kelvin.
    var initialTemperature: Double
    /// The characteristic damping time.
    var damping: Double
    /// The subsystem heat capacities.
    var heatCapacity: HeatCapacity?
    /// The subsystem coupling strengths.
    var coupling: Coupling?

    /// Creates a two-temperature model configuration.
    /// - Parameters:
    ///   - effectiveThickness: The effective thickness of the heated layer.
    ///   - initialTemperature: The initial temperature in kelvin.
    ///   - damping: The characteristic damping time.
    ///   - heatCapacity: The subsystem heat capacities.
    ///   - coupling: The subsystem coupling strengths.
    init(
      effectiveThickness: Double? = Double(), initialTemperature: Double? = Double(),
      damping: Double? = Double(), heatCapacity: HeatCapacity? = HeatCapacity(),
      coupling: Coupling? = Coupling()
    ) {
      self.effectiveThickness = effectiveThickness!
      self.initialTemperature = initialTemperature!
      self.damping = damping!
      self.heatCapacity = heatCapacity!
      self.coupling = coupling!
    }

    private enum CodingKeys: String, CodingKey {
      case effectiveThickness = "EffectiveThickness"
      case initialTemperature = "InitialTemperature"
      case damping = "Damping"
      case heatCapacity = "HeatCapacity"
      case coupling = "Coupling"
    }
  }

  /// The current simulation time.
  var currentTime: Double
  /// The coupled subsystem temperatures.
  var temperatures: Temperatures
  /// The laser pulse description.
  var pulse: Pulse
  /// The two-temperature model parameters.
  var ttm: TTM

  /// Creates a laser excitation model.
  /// - Parameters:
  ///   - currentTime: The current simulation time.
  ///   - temperatures: The initial subsystem temperatures.
  ///   - pulse: The laser pulse description.
  ///   - ttm: The two-temperature model parameters.
  init(
    currentTime: Double? = Double(), temperatures: Temperatures? = Temperatures(),
    pulse: Pulse? = Pulse(), ttm: TTM? = TTM()
  ) {
    self.currentTime = currentTime!
    self.temperatures = temperatures!
    self.pulse = pulse!
    self.ttm = ttm!
  }

  private enum CodingKeys: String, CodingKey {
    case currentTime = "CurrentTime"
    case temperatures
    case pulse
    case ttm
  }

  /// Computes the instantaneous laser power at a given time.
  /// - Parameter time: The simulation time at which to evaluate the pulse.
  /// - Returns: The instantaneous absorbed power for the configured pulse shape.
  internal func computeInstantPower(time: Double) -> Double {
    var power: Double = Double()

    switch self.pulse.form.lowercased() {
    case "gaussian":
      let Φ: Double = self.pulse.fluence
      let σ: Double = self.pulse.duration
      let δ: Double = self.pulse.delay
      let ζ: Double = self.ttm.effectiveThickness
      power = (Φ / (σ * ζ)) * exp(-((time - δ) * (time - δ)) / (0.36 * σ * σ))
    default: break
    }
    return power
  }

  /// Computes the Debye heat capacity integral for a given temperature.
  /// - Parameters:
  ///   - temperature: The temperature in kelvin.
  ///   - debyeTemperature: The Debye temperature in kelvin.
  /// - Returns: The dimensionless Debye heat capacity evaluated by Gauss-Legendre quadrature.
  internal func computeDebyeHeatCapacity(temperature: Double, debyeTemperature: Double) -> Double {

    let u: Double = debyeTemperature / temperature

    // Define the integrand function: f(x) = (x^4 * exp(x)) / (exp(x) - 1)^2
    let integrand: (Double) -> Double = { x in
      return (pow(x, 4) * exp(x)) / pow((exp(x) - 1), 2)
    }

    // Use Gauss-Legendre integration over [0, u]
    let integral: Double = integrateGaussLegendre(
      function: integrand,
      lowerBound: 0.0,
      upperBound: u
    )

    // Apply final scaling: = 4.5 * u^(-2)
    return integral * 4.5 * pow(u, -2)
  }

  /// Evaluates the right-hand side of the two-temperature rate equations.
  /// - Parameters:
  ///   - time: The current simulation time.
  ///   - temperatures: The current subsystem temperatures.
  /// - Returns: The time derivatives of the electron and phonon temperatures.
  private func twoTemperatureRate(time: Double, temperatures: Temperatures) -> Temperatures {
    let g: Double = self.ttm.coupling!.electronPhonon
    let γ: Double = self.ttm.heatCapacity!.electron  // Ce=gamma*Te
    let Cp: Double = self.ttm.heatCapacity!.phonon
    let τ_ls: Double = self.ttm.damping
    let T_ref: Double = self.ttm.initialTemperature

    let Te: Double = temperatures.electron
    let Ti: Double = temperatures.phonon

    var rate: Temperatures = LaserExcitation.Temperatures()

    var f0: Double = computeInstantPower(time: time)
    f0 = f0 / (γ * Te)  // Laser power
    f0 -= (g / γ) * (1.0 - (Ti / Te))  // f[0]=dTe/dt
    rate.electron = f0 - (1.0 / (τ_ls)) * (Te - T_ref)  // Newton cooling
    rate.phonon = (g / Cp) * (Te - Ti)  // f[1]=dTi/dt
    return rate
  }

  /// Evaluates an experimental two-temperature rate variant.
  ///
  /// This path is currently unused by the public simulation methods and prints diagnostic values.
  /// - Parameters:
  ///   - time: The current simulation time.
  ///   - temperatures: The current subsystem temperatures.
  /// - Returns: The time derivatives of the electron and phonon temperatures.
  private func twoTemperatureExperimentalRate(time: Double, temperatures: Temperatures)
    -> Temperatures
  {
    let g: Double = self.ttm.coupling!.electronPhonon
    let γ: Double = self.ttm.heatCapacity!.electron  // Ce=gamma*Te
    let Cp0: Double = self.ttm.heatCapacity!.phonon
    let τ_ls: Double = self.ttm.damping
    let T_ref: Double = self.ttm.initialTemperature
    let alp: Double = 797.8
    let epsl: Double = 1.934e-19
    let Kb: Double = k_B.value / joule.value
    let N_os: Double = 4.820e28
    let b: Double = 3.463e1

    let Te: Double = temperatures.electron
    let Ti: Double = temperatures.phonon

    var rate: Temperatures = LaserExcitation.Temperatures()

    let x: Double = epsl / (Kb * Te)
    let gep: Double = g * (1 / (Te + alp))
    let fx: Double = exp(x) - 1
    let Ce: Double = 3 * N_os * Kb * pow(x, 2) * (exp(x) / pow(fx, 2)) + b * Te + γ
    let Cp: Double = Cp0

    print("Gep" + String(gep))
    print("Ce" + String(Ce))
    print("Cp" + String(Cp))

    var f0: Double = computeInstantPower(time: time)
    f0 = f0 / (Ce)  // Laser power
    f0 -= (gep / Ce) * (Te - Ti)  // f[0]=dTe/dt
    rate.electron = f0 - (1.0 / (τ_ls)) * (Te - T_ref)  // Newton cooling
    rate.phonon = (gep / Cp) * (Te - Ti)  // f[1]=dTi/dt
    return rate
  }

  /// Evaluates the right-hand side of the three-temperature rate equations.
  ///
  /// This path is currently unused by the public simulation methods.
  /// - Parameters:
  ///   - time: The current simulation time.
  ///   - temperatures: The current subsystem temperatures.
  /// - Returns: The time derivatives of the electron, phonon, and spin temperatures.
  private func threeTemperatureRate(time: Double, temperatures: Temperatures) -> Temperatures {
    let gel: Double = self.ttm.coupling!.electronPhonon
    let ges: Double = self.ttm.coupling!.electronSpin
    let gps: Double = self.ttm.coupling!.phononSpin
    let γ: Double = self.ttm.heatCapacity!.electron  // Ce=gamma*Te
    let Cp: Double = self.ttm.heatCapacity!.phonon
    let Cs: Double = self.ttm.heatCapacity!.spin
    let τ_ls: Double = self.ttm.damping
    let T_ref: Double = self.ttm.initialTemperature

    let Te: Double = temperatures.electron
    let Ti: Double = temperatures.phonon
    let Ts: Double = temperatures.spin

    var rate: Temperatures = LaserExcitation.Temperatures()

    var f0: Double = computeInstantPower(time: time)
    f0 = f0 / (γ * Te)  // Laser power
    f0 -= (gel / γ) * (1.0 - (Ti / Te))  // f[0]=dTe/dt
    f0 -= (ges / γ) * (1.0 - (Ts / Te))
    rate.electron = f0 - (1.0 / (τ_ls)) * (Te - T_ref)  // Newton cooling
    rate.phonon = (gel / Cp) * (Te - Ti) + (gps / Cp) * (Ts - Ti)  // f[1]=dTi/dt
    rate.spin =
      (ges / (Cs * pow(Ts, 1.5))) * (Te - Ts) + (gps / (Cs * pow(Ts, 1.5))) * (Ti - Ts)
    return rate
  }

  /// Advances the subsystem temperatures using the selected integration method.
  ///
  /// Supported methods are `"euler"`/`"rk1"`, `"rk2"`, and `"rk4"`. Unknown methods leave the
  /// temperatures unchanged. The two-temperature rate equations are used.
  /// - Parameters:
  ///   - method: The integration method name.
  ///   - Δt: The time step.
  internal func advanceTemperaturesGaussian(method: String, Δt: Double) {
    switch method.lowercased() {
    case "euler", "rk1":
      self.temperatures +=
        Δt * twoTemperatureRate(time: self.currentTime, temperatures: self.temperatures)
    case "rk2":
      let k1: Temperatures =
        self.temperatures
        + 0.5 * Δt * twoTemperatureRate(time: self.currentTime, temperatures: self.temperatures)
      self.temperatures +=
        Δt * twoTemperatureRate(time: self.currentTime + 0.5 * Δt, temperatures: k1)
    case "rk4":
      let k1: Temperatures = twoTemperatureRate(
        time: self.currentTime, temperatures: self.temperatures)
      let k2: Temperatures = twoTemperatureRate(
        time: self.currentTime + 0.5 * Δt, temperatures: self.temperatures + 0.5 * Δt * k1)
      let k3: Temperatures = twoTemperatureRate(
        time: self.currentTime + 0.5 * Δt, temperatures: self.temperatures + 0.5 * Δt * k2)
      let k4: Temperatures = twoTemperatureRate(
        time: self.currentTime + Δt, temperatures: self.temperatures + Δt * k3)
      self.temperatures += (Δt / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
    default: break
    }
  }

  /// Serializes the laser excitation state to a JSON string.
  /// - Returns: A JSON string representation of this model.
  /// - Note: Traps if the encoded data cannot be converted to a UTF-8 string.
  internal func jsonify() throws -> String {
    let data: Data = try JSONEncoder().encode(self)
    let jsonString: String? = String(data: data, encoding: .utf8)
    return jsonString!
  }
}
