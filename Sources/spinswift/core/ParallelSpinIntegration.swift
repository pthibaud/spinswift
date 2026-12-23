// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

// MARK: - Integration Methods

/// The numerical integration method used to advance spins.
public enum SpinIntegrationMethod {
  /// Integrates spins with the explicit Euler method.
  /// - Parameter dt: The time step for the Euler update.
  case euler(dt: Double)

  /// Integrates spins with a symplectic splitting method.
  /// - Parameters:
  ///   - dt: The time step for the symplectic update.
  ///   - order: The order of the symplectic splitting scheme.
  case symplectic(dt: Double, order: SymplecticOrder)
}

/// The order of a symplectic integration scheme.
public enum SymplecticOrder {
  /// A second-order symplectic splitting scheme.
  case second
}

// MARK: - Spin State

/// A collection of spin moments that can be integrated as an ensemble.
public struct SpinEnsemble {
  /// The spin moment vectors in the ensemble.
  public var moments: [Vector3]

  /// The number of spins in the ensemble.
  public var count: Int { moments.count }

  /// Accesses the spin moment at the specified index.
  /// - Parameter index: The index of a spin moment in `moments`.
  /// - Returns: The spin moment vector at `index`.
  public subscript(index: Int) -> Vector3 {
    get { moments[index] }
    set { moments[index] = newValue }
  }

  /// Creates an ensemble of uniformly distributed random spin moments.
  /// - Parameter count: The number of spin moments to generate.
  /// - Returns: An ensemble containing `count` random spin moment vectors.
  public static func random(count: Int) -> SpinEnsemble {
    var spins: [Vector3] = [Vector3]()
    for _ in 0..<count {
      let r: Double = Double.random(in: -1...1)
      let theta: Double = Double.random(in: 0...2 * .pi)
      let x: Double = r * cos(theta)
      let y: Double = r * sin(theta)
      let z: Double = sqrt(max(0, 1 - x * x - y * y))
      spins.append(Vector3(x: x, y: y, z: z))
    }
    return SpinEnsemble(moments: spins)
  }

  /// Creates an ensemble from the given spin moments.
  /// - Parameter moments: The spin moment vectors that make up the ensemble.
  public init(moments: [Vector3]) {
    self.moments = moments
  }

  /// The vector sum of all spin moments in the ensemble.
  public var magnetization: Vector3 {
    var totalMagnetization: Vector3 = Vector3()
    for moment: Vector3 in moments {
      totalMagnetization += moment
    }
    return totalMagnetization
  }

  /// The average spin moment vector of the ensemble.
  ///
  /// Returns the zero vector when the ensemble is empty.
  public var averageMagnetization: Vector3 {
    guard !moments.isEmpty else { return Vector3() }
    let spinCount: Double = Double(count)
    return Vector3(
      x: magnetization.x / spinCount, y: magnetization.y / spinCount,
      z: magnetization.z / spinCount)
  }
}

// MARK: - Integration Protocol

/// A type that advances an array of spin moments by one time step.
public protocol SpinIntegrator {
  /// The name of the integration method.
  var methodName: String { get }

  /// Advances the given spin moments by one time step.
  /// - Parameters:
  ///   - spins: The spin moment vectors to update in place.
  ///   - effectiveField: A closure returning the effective field at a spin index.
  ///   - dt: The time step for the update.
  mutating func step(spins: inout [Vector3], effectiveField: (Int) -> Vector3, dt: Double)
}

// MARK: - Concrete Integrators

/// An explicit Euler integrator for spin dynamics.
public struct EulerIntegrator: SpinIntegrator {
  /// The name of the integration method.
  public let methodName: String = "Euler"

  /// Advances the given spin moments by one explicit Euler step.
  /// - Parameters:
  ///   - spins: The spin moment vectors to update in place.
  ///   - effectiveField: A closure returning the effective field at a spin index.
  ///   - dt: The time step for the update.
  public mutating func step(spins: inout [Vector3], effectiveField: (Int) -> Vector3, dt: Double) {
    for index: Int in spins.indices {
      let field: Vector3 = effectiveField(index)
      spins[index] += dt * (spins[index] × field)
    }
  }
}

/// A symplectic splitting integrator for spin dynamics.
public struct SymplecticIntegrator: SpinIntegrator {
  /// The order of the symplectic splitting scheme.
  public let order: SymplecticOrder

  /// The name of the integration method.
  public let methodName: String

  /// Creates a symplectic integrator with the specified order.
  /// - Parameter order: The order of the symplectic splitting scheme. Defaults to `.second`.
  public init(order: SymplecticOrder = .second) {
    self.order = order
    self.methodName = order == .second ? "Symplectic(2nd)" : "Symplectic(4th)"
  }

  /// Advances the given spin moments by one symplectic step.
  /// - Parameters:
  ///   - spins: The spin moment vectors to update in place.
  ///   - effectiveField: A closure returning the effective field at a spin index.
  ///   - dt: The time step for the update.
  public mutating func step(spins: inout [Vector3], effectiveField: (Int) -> Vector3, dt: Double) {
    let halfStep: Double = 0.5 * dt
    for index: Int in spins.indices {
      let field: Vector3 = effectiveField(index)
      spins[index] += halfStep * (spins[index] × field)
      let nextField: Vector3 = effectiveField(index)
      spins[index] += halfStep * (spins[index] × nextField)
    }
  }
}

// MARK: - Parallel Execution

/// A strategy for parallelizing spin integration.
public enum ParallelStrategy {
  /// Runs integration concurrently with the given thread count.
  case concurrent(Int)

  /// Runs integration sequentially.
  case sequential
}

/// A utility for executing spin integration work in parallel.
public final class ParallelSpinExecutor {
  /// The maximum number of threads available to the executor.
  let threadCount: Int

  /// Creates a parallel spin executor.
  /// - Parameter threadCount: The requested number of threads. Values below one are
  ///   clamped to one.
  public init(threadCount: Int = 4) {
    self.threadCount = max(1, threadCount)
  }

  /// Applies a closure to each index in `0..<iterations` and collects the results.
  /// - Parameters:
  ///   - iterations: The number of iterations to execute.
  ///   - body: A closure that maps an iteration index to a result.
  /// - Returns: An array of results in iteration order.
  public class func concurrentPerform<T>(iterations: Int, body: (Int) -> T) -> [T] {
    var results: [T] = [T]()
    for index: Int in 0..<iterations {
      results.append(body(index))
    }
    return results
  }

  /// Executes a single parallel mapping step over the given iteration count.
  /// - Parameters:
  ///   - count: The number of iterations to execute.
  ///   - body: A closure that maps an iteration index to a result.
  /// - Returns: An array of results in iteration order.
  public class func executeParallelStep<T>(_ count: Int, body: (Int) -> T) -> [T] {
    concurrentPerform(iterations: count, body: body)
  }

  /// Waits for any outstanding executor work to finish.
  ///
  /// The current implementation has no asynchronous work to wait for and returns immediately.
  public class func synchronize() {}
}

// MARK: - High-Level API

/// Integrates a spin ensemble for a fixed number of steps.
///
/// The method selects a fixed time step of `0.01` for Euler integration and `0.001` for
/// symplectic integration. The supplied `strategy` is currently not used to dispatch work.
///
/// - Parameters:
///   - ensemble: The initial spin ensemble to evolve.
///   - method: The integration method to apply.
///   - strategy: The parallel execution strategy. Currently ignored; evaluation runs sequentially.
///   - externalField: A closure returning the external field for a spin index.
///   - innerField: A closure returning the internal field for the current ensemble state.
///   - steps: The number of integration steps to perform.
/// - Returns: The evolved spin ensemble after `steps` integration steps.
public func integrate(
  _ ensemble: SpinEnsemble,
  method: SpinIntegrationMethod,
  strategy: ParallelStrategy = .concurrent(4),
  externalField: (Int) -> Vector3,
  innerField: (SpinEnsemble) -> Vector3 = { _ in Vector3() },
  steps: Int
) -> SpinEnsemble {
  var result: SpinEnsemble = ensemble
  let isEuler: Bool
  if case .euler = method { isEuler = true } else { isEuler = false }
  let dt: Double = isEuler ? 0.01 : 0.001
  var integrator: any SpinIntegrator
  if isEuler {
    integrator = EulerIntegrator()
  } else {
    integrator = SymplecticIntegrator(order: .second)
  }
  for _ in 0..<steps {
    let fieldState: SpinEnsemble = result
    integrator.step(
      spins: &result.moments,
      effectiveField: { index in externalField(index) + innerField(fieldState) },
      dt: dt)
  }
  return result
}

/// Advances a copy of a spin ensemble by one step.
///
/// The current implementation integrates a local copy of `ensemble` and does not write the
/// updated moments back into the caller's ensemble. The caller-provided `strategy` and
/// `innerField` parameters are currently unused, and the function returns a zero vector.
///
/// - Parameters:
///   - ensemble: The spin ensemble to copy for a single integration step.
///   - method: The integration method to apply.
///   - strategy: The parallel execution strategy. Currently ignored.
///   - externalField: A closure returning the external field for a spin index.
///   - innerField: A closure returning the internal field for the ensemble. Currently ignored.
/// - Returns: A zero vector.
@discardableResult
public func advanceStep(
  _ ensemble: inout SpinEnsemble,
  method: SpinIntegrationMethod,
  strategy: ParallelStrategy = .concurrent(4),
  externalField: (Int) -> Vector3,
  innerField: (SpinEnsemble) -> Vector3 = { _ in Vector3() }
) -> Vector3 {
  var steppedEnsemble: SpinEnsemble = ensemble
  let isEuler: Bool
  if case .euler = method { isEuler = true } else { isEuler = false }
  let dt: Double = isEuler ? 0.01 : 0.001
  if isEuler {
    var integrator: EulerIntegrator = EulerIntegrator()
    integrator.step(spins: &steppedEnsemble.moments, effectiveField: externalField, dt: dt)
  } else {
    var integrator: SymplecticIntegrator = SymplecticIntegrator(order: .second)
    integrator.step(spins: &steppedEnsemble.moments, effectiveField: externalField, dt: dt)
  }
  return Vector3()
}

// MARK: - Supporting Types

/// The default time step used for spin integration.
public let defaultTimeStep: Double = 0.01

/// The default number of threads used for parallel spin integration.
public let defaultThreadCount: Int = 4

/// The gyromagnetic ratio used by the simplified spin update equations.
public let gyromagneticRatio: Double = 1.0

/// The default time step value kept alongside `defaultTimeStep` for existing callers.
public let defaultTimeStepValue: Double = 0.01

/// The default thread count kept alongside `defaultThreadCount` for existing callers.
public let defaultThreadCountValue: Int = 4

/// The gyromagnetic ratio value kept alongside `gyromagneticRatio` for existing callers.
public let gyromagneticRatioValue: Double = 1.0

/// Returns whether a spin ensemble contains at least one spin moment.
/// - Parameter e: The ensemble to validate.
/// - Returns: `true` when `e` has at least one moment and a positive count.
public func validate(e: SpinEnsemble) -> Bool { !e.moments.isEmpty && e.count > 0 }
