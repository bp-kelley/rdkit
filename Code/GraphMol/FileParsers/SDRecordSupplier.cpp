//
//  Copyright (C) 2026 Brian Kelley
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include "SDRecordSupplier.h"
#include "FileParserUtils.h"

#include <RDGeneral/FileParseException.h>
#include <RDGeneral/RDLog.h>

#include <sstream>
#include <string_view>
#include <vector>

namespace RDKit {
namespace v2 {
namespace FileParsers {

namespace {
inline bool startsWith(std::string_view str, std::string_view prefix) {
  return str.substr(0, prefix.size()) == prefix;
}
inline bool isSDTerminator(std::string_view line) {
  return startsWith(line, "$$$$");
}
inline bool isMolBlockEnd(std::string_view line) { return startsWith(line, "M  END"); }
inline bool isBlank(std::string_view line) {
  return FileParserUtils::strip(line).empty();
}

[[noreturn]] void throwAtLine(const std::string &msg, unsigned int line) {
  std::ostringstream errout;
  errout << msg << " (line " << line << ")";
  throw FileParseException(errout.str());
}

// Tracks the BEGIN/END block structure of a V3000 CTAB
class V3000BlockChecker {
 public:
  void addLine(std::string_view line, unsigned int lineNum) {
    auto block = line.substr(7);
    if (!block.empty() && block.back() == '-') {
      //  see MolFileParser continuation character handling, continues on next line
      d_line += block.substr(0, block.size() - 1);
      d_continued = true;
      return;
    }
    d_line += block;
    d_continued = false;
    processLine(lineNum);
    d_line.clear();
  }

  void finish(unsigned int lineNum) const {
    // various error states...
    if (d_continued) {
      throwAtLine("V3000 continuation line is followed by M  END", lineNum);
    }
    if (!d_sawCtab) {
      throwAtLine("BEGIN CTAB not found in V3000 mol block", lineNum);
    }
    if (!d_openBlocks.empty()) {
      throwAtLine("M  END found before END " + d_openBlocks.back() +
                      " in V3000 mol block",
                  lineNum);
    }
  }

 private:
  void processLine(unsigned int lineNum) {
    // process the currentline.
    //  XXX do continuation lines mess up lineNum???
    auto trimmed = std::string(FileParserUtils::strip(d_line));
    boost::to_upper(trimmed);
    std::istringstream tokens(trimmed);
    std::string keyword;
    std::string blockName;
    tokens >> keyword >> blockName;

    if (d_firstLine) {
      d_firstLine = false;
      if (keyword != "BEGIN" || blockName != "CTAB") {
        throwAtLine("BEGIN CTAB line not found in V3000 mol block", lineNum);
      }
    }
    if (keyword == "BEGIN") {
      if (blockName.empty()) {
        throwAtLine("BEGIN without a block name in V3000 mol block", lineNum);
      }
      if (blockName == "CTAB") {
        d_sawCtab = true;
      }
      d_openBlocks.push_back(blockName);
    } else if (keyword == "END") {
      if (blockName.empty()) {
        throwAtLine("END without a block name in V3000 mol block", lineNum);
      }
      if (d_openBlocks.empty()) {
        throwAtLine(
            "END " + blockName + " without a matching BEGIN in V3000 mol block",
            lineNum);
      }
      if (d_openBlocks.back() != blockName) {
        throwAtLine("END " + blockName + " found where END " +
                        d_openBlocks.back() +
                        " was expected in V3000 mol block",
                    lineNum);
      }
      d_openBlocks.pop_back();
    }
  }

  std::string d_line;
  std::vector<std::string> d_openBlocks;
  bool d_continued = false;
  bool d_firstLine = true;
  bool d_sawCtab = false;
};

}  // namespace

SDRecordSupplier::SDRecordSupplier(std::istream &inStream,
                               const SDRecordSupplierParams &params)
    : dp_inStream(&inStream), d_params(params) {}

namespace {
// reads a line, stripping a trailing '\r'. Returns false at the end of input.
bool readLine(std::istream &inStream, std::string &line,
              unsigned int &lineNum) {
  if (!std::getline(inStream, line)) {
    return false;
  }
  ++lineNum;
  // remove windows/msdos line chars
  if (!line.empty() && line.back() == '\r') {
    line.pop_back();
  }
  return true;
}

void checkCountsLine(const std::string &counts, unsigned int lineNum,
                     bool strictParsing, bool &isV3000) {
  // this follows the checks done by the mol file parser
  isV3000 = false;
  if (counts.size() <= 35) {
    // no version string, this is a V2000 mol block
    return;
  }
  std::string msg;
  if (counts.size() < 39 || counts[34] != 'V') {
    msg = "CTAB version string invalid";
  } else if (counts.substr(34, 5) == "V3000") {
    isV3000 = true;
    return;
  } else if (counts.substr(34, 5) != "V2000") {
    msg = "Unsupported CTAB version: '" + counts.substr(34, 5) + "'";
  } else {
    return;
  }
  if (strictParsing) {
    throwAtLine(msg, lineNum);
  }
  BOOST_LOG(rdWarningLog) << msg << " at line " << lineNum << std::endl;
}
}  // namespace

// Reads the mol block of the next record into molBlock. Returns false if
// only blank lines remain in the input.
bool SDRecordSupplier::readMolBlock(std::string &molBlock) {
  molBlock.clear();
  std::string line;
  bool hasNonBlankLines = false;

  auto addLine = [&]() {
    if (!hasNonBlankLines && !isBlank(line)) {
      hasNonBlankLines = true;
    }
    molBlock += line;
    molBlock += '\n';
  };
  auto checkForTerminator = [&](const char *where) {
    if (isSDTerminator(line)) {
      // the terminator belongs to this (broken) record, so there is no need
      // to skip forward to the next one
      df_skipNeeded = false;
      throwAtLine(
          std::string("$$$$ found before the end of the mol block ") + where,
          d_line);
    }
  };

  // the header block (3 lines) and the counts line
  for (unsigned int i = 0; i < 4; ++i) {
    if (!readLine(*dp_inStream, line, d_line)) {
      if (!hasNonBlankLines) {
        return false;
      }
      throwAtLine("Unexpected end of input in the mol block header", d_line);
    }
    checkForTerminator(i < 3 ? "(in the header block)"
                             : "(at the counts line)");
    addLine();
  }
  bool isV3000 = false;
  checkCountsLine(line, d_line, d_params.strictParsing, isV3000);

  V3000BlockChecker v3000Checker;
  while (true) {
    if (!readLine(*dp_inStream, line, d_line)) {
      if (!hasNonBlankLines) {
        // nothing but blank lines at the end of the input
        return false;
      }
      throwAtLine("Unexpected end of input before M  END", d_line);
    }
    checkForTerminator("(M  END not found)");
    if (isMolBlockEnd(line)) {
      if (isV3000) {
        v3000Checker.finish(d_line);
      }
      addLine();
      break;
    }
    if (isV3000) {
      if (!startsWith(line, "M  V30 ")) {
        throwAtLine("Line in V3000 mol block does not start with 'M  V30 '",
                    d_line);
      }
      v3000Checker.addLine(line, d_line);
    }
    addLine();
  }
  return true;
}

void SDRecordSupplier::skip() {
  std::string line;
  while (readLine(*dp_inStream, line, d_line)) {
    if (isSDTerminator(line)) {
      return;
    }
  }
  df_end = true;
}

std::optional<SDRecord> SDRecordSupplier::next() {
  if (df_end) {
    return std::nullopt;
  }
  d_recordStartLine = d_line;
  df_skipNeeded = true;

  std::string molBlock;
  try {
    if (!readMolBlock(molBlock)) {
      df_end = true;
      return std::nullopt;
    }
  } catch (const FileParseException &) {
    if (df_skipNeeded) {
      skip();
    }
    throw;
  }

  Dict sdData;
  bool foundTerminator = false;
  try {
    foundTerminator = FileParserUtils::parseSDDataItems(
        *dp_inStream, d_line, d_params.strictParsing,
        [&sdData](const std::string &label, const std::string &value) {
          std::string val = value;
          sdData.setVal(label, val);
        });
  } catch (const FileParseException &e) {
    auto errLine = d_line;
    skip();
    throwAtLine(e.what(), errLine);
  }

  if (!foundTerminator) {
    df_end = true;
    if (!d_params.allowMissingFinalTerminator) {
      throwAtLine("Record starting at line " +
                      std::to_string(d_recordStartLine) +
                      " is not terminated by $$$$",
                  d_line);
    }
  }
  ++d_numRecords;
  return SDRecord(d_recordStartLine, std::move(molBlock), std::move(sdData));
}

}  // namespace FileParsers
}  // namespace v2
}  // namespace RDKit
