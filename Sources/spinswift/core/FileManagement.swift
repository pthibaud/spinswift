// This work is licensed under the Creative Commons Attribution-ShareAlike 4.0
// International License. To view a copy of this license, visit
// http://creativecommons.org/licenses/by-sa/4.0/ or send a letter to
// Creative Commons, PO Box 1866, Mountain View, CA 94042, USA.
import Foundation

// MARK: - File Saving

/// Saves a text payload to a `.dat` file in the user's document directory.
///
/// The document directory is resolved with `try!`, so resolution failures trap. Write failures are
/// printed and not thrown.
/// - Parameters:
///   - data: The text payload to write.
///   - fileName: The destination file name (the `.dat` extension is appended).
internal func saveToFile(data: String, fileName: String) {
  let documentDirectory: URL = try! FileManager.default.url(
    for: .documentDirectory, in: .userDomainMask, appropriateFor: nil, create: true)
  let fileURL: URL = documentDirectory.appendingPathComponent(fileName).appendingPathExtension(
    "dat")
  print("Simulation saved in \(fileURL.path)")
  do {
    // Write to a file
    try data.write(to: fileURL, atomically: true, encoding: .utf8)
  } catch {
    print("Failed writing to URL: \(fileURL), Error: \(error.localizedDescription)")
  }
}

/// A utility that streams text lines to a `.dat` file incrementally.
internal class FileStreamer {
  /// The open handle for the destination file.
  private let fileHandle: FileHandle
  /// The destination file URL.
  private let url: URL

  /// Opens (or creates and truncates) a streaming output file in the document directory.
  /// - Parameter fileName: The destination file name (the `.dat` extension is appended).
  /// - Throws: An error if the document directory or output file cannot be opened.
  init(fileName: String) throws {
    let documentDirectory: URL = try FileManager.default.url(
      for: .documentDirectory, in: .userDomainMask, appropriateFor: nil, create: true)
    self.url = documentDirectory.appendingPathComponent(fileName).appendingPathExtension("dat")

    // Create the file if it doesn't exist
    if !FileManager.default.fileExists(atPath: url.path) {
      _ = FileManager.default.createFile(atPath: url.path, contents: nil)
    }

    self.fileHandle = try FileHandle(forWritingTo: url)
    try fileHandle.truncate(atOffset: 0)  // Clear existing content
    print("Simulation streaming to \(url.path)")
  }

  /// Appends a line of text followed by a newline.
  /// - Parameter line: The text line to write.
  internal func writeLine(_ line: String) {
    if let data: Data = (line + "\n").data(using: .utf8) {
      fileHandle.write(data)
    }
  }

  /// Closes the underlying file handle, ignoring close errors.
  internal func close() {
    try? fileHandle.close()
  }
}
