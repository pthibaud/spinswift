// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation
import Logging
import PythonKit

/// Tools to set up the Python environment managed by `uv`.
///
/// Finds the project Python installation.
/// Sets `PYTHON_LIBRARY` and `sys.path` so `PythonKit` works with the `.venv` environment.
public enum PythonEnvironment {

  // MARK: - Public API

  /// Sets up PythonKit to use the project Python and `.venv`.
  public static func configure() {
    guard
      let root: URL = findProjectRoot(),
      let version: String = readPythonVersion(at: root),
      isValidVersion(version),
      let env: PythonEnvironment.Env = discover(version: version)
    else { return }

    setenv("PYTHON_LIBRARY", env.libraryPath, 1)

    let sys: PythonObject = Python.import("sys")
    sys.path.clear()
    sys.path.extend(env.sysPath)
    appendVenvSitePackages(root: root, version: version, to: sys)
  }

  // MARK: - Types

  /// Holds the Python library path and `sys.path` entries for a uv-managed interpreter.
  struct Env {
    /// The path to the Python shared library used by `PythonKit`.
    let libraryPath: String
    /// The `sys.path` entries reported by the interpreter.
    let sysPath: [String]
  }

  // MARK: - Private

  private static let logger: Logger = Logger(label: "spinswift.PythonEnvironment")
  private static let fm: FileManager = FileManager.default
  private static let uvRoot: URL = fm.homeDirectoryForCurrentUser.appendingPathComponent(
    ".local/share/uv/python")

  /// Python script that prints the library path then `sys.path`.
  private static let probeScript: String = """
    import sys, sysconfig, os
    print(os.path.join(
      sysconfig.get_config_var('LIBDIR'),
      sysconfig.get_config_var('LDLIBRARY')))
    print('\\n'.join(sys.path))
    """

  private static let versionRegex: NSRegularExpression = {
    // Safe: pattern is a compile-time constant.
    return try! NSRegularExpression(pattern: #"^[0-9]+(\.[0-9]+){0,2}$"#)
  }()

  /// Checks if `s` is a valid Python version such as `3.11` or `3.11.15`.
  private static func isValidVersion(_ s: String) -> Bool {
    versionRegex.firstMatch(in: s, range: NSRange(s.startIndex..., in: s)) != nil
  }

  /// Walks up parent directories to find the project root.
  ///
  /// First looks for a directory with both `.python-version` and `.venv`.
  /// Then falls back to a directory with only `.python-version`.
  private static func findProjectRoot(maxDepth: Int = 32) -> URL? {
    var current: URL = URL(fileURLWithPath: fm.currentDirectoryPath)
    var versionOnlyFallback: URL?

    for _ in 0..<maxDepth {
      let hasVersion: Bool = fm.fileExists(
        atPath: current.appendingPathComponent(".python-version").path)
      let hasVenv: Bool = fm.fileExists(atPath: current.appendingPathComponent(".venv").path)

      if hasVersion && hasVenv { return current }
      if hasVersion { versionOnlyFallback = current }

      guard current.path != current.deletingLastPathComponent().path else { break }
      current = current.deletingLastPathComponent()
    }
    return versionOnlyFallback
  }

  /// Reads the `.python-version` file at the project root.
  private static func readPythonVersion(at root: URL) -> String? {
    let versionFile: URL = root.appendingPathComponent(".python-version")
    guard let raw: String = try? String(contentsOf: versionFile, encoding: .utf8) else {
      logger.error("Could not read .python-version at \(versionFile.path)")
      return nil
    }
    return raw.trimmingCharacters(in: .whitespacesAndNewlines)
  }

  /// Finds the library path and `sys.path` for the requested Python version.
  private static func discover(version: String) -> Env? {
    guard
      let versionDir: URL = findVersionDirectory(version: version),
      fm.fileExists(atPath: versionDir.appendingPathComponent("bin/python3").path)
    else { return nil }

    return queryPython(executable: versionDir.appendingPathComponent("bin/python3"))
  }

  /// Finds the first `cpython-<version>*` directory under the uv root.
  private static func findVersionDirectory(version: String) -> URL? {
    (try? fm.contentsOfDirectory(at: uvRoot, includingPropertiesForKeys: nil))?.first {
      $0.lastPathComponent.contains("cpython-\(version)")
    }
  }

  /// Runs the Python executable with `probeScript` and parses the output.
  private static func queryPython(executable: URL) -> Env? {
    let process: Process = Process()
    let pipe: Pipe = Pipe()
    process.executableURL = executable
    process.arguments = ["-c", probeScript]
    process.standardOutput = pipe

    do {
      try process.run()
    } catch {
      logger.error("Failed to run \(executable.path): \(error.localizedDescription)")
      return nil
    }
    process.waitUntilExit()

    let data: Data = pipe.fileHandleForReading.readDataToEndOfFile()
    guard let output: String = String(data: data, encoding: .utf8) else {
      logger.error("Could not decode Python probe output.")
      return nil
    }

    let lines: [String] = output.components(separatedBy: .newlines)
    guard let libraryPath: String = lines.first?.nonEmpty else { return nil }
    let sysPath: [String] = lines.dropFirst().compactMap { $0.nonEmpty }
    return Env(libraryPath: libraryPath, sysPath: sysPath)
  }

  /// Adds the `.venv` site-packages directory to `sys.path` if it exists.
  private static func appendVenvSitePackages(root: URL, version: String, to sys: PythonObject) {
    let sitePath: String =
      root
      .appendingPathComponent(".venv/lib/python\(version)/site-packages")
      .path

    guard fm.fileExists(atPath: sitePath) else {
      logger.warning("site-packages not found at \(sitePath)")
      return
    }
    if !(Bool(sys.path.__contains__(sitePath)) ?? false) {
      sys.path.append(sitePath)
    }
  }
}

extension String {
  fileprivate var nonEmpty: String? { isEmpty ? nil : self }
}
