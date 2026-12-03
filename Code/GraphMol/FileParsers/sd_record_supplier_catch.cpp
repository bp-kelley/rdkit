//
//  Copyright (C) 2026 Brian Kelley
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
//  note: Tests were written by claude code

#include "RDGeneral/test.h"
#include <catch2/catch_all.hpp>

#include <RDGeneral/FileParseException.h>
#include <GraphMol/RDKitBase.h>
#include <GraphMol/FileParsers/FileParsers.h>
#include <GraphMol/FileParsers/MolSupplier.h>
#include <GraphMol/FileParsers/SDRecordSupplier.h>

#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace RDKit;
using RDKit::v2::FileParsers::SDRecord;
using RDKit::v2::FileParsers::SDRecordSupplier;
using RDKit::v2::FileParsers::SDRecordSupplierParams;

namespace {
const std::string v2000Block = R"CTAB(ethanol
     RDKit          2D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
)CTAB";

const std::string v3000Block = R"CTAB(methanol
     RDKit          2D

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 2 1 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0.000000 0.000000 0.000000 0
M  V30 2 O 1.299038 0.750000 0.000000 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 END CTAB
M  END
)CTAB";

std::vector<SDRecord> readAll(const std::string &text,
                              const SDRecordSupplierParams &params = {}) {
  std::istringstream iss(text);
  SDRecordSupplier reader(iss, params);
  std::vector<SDRecord> res;
  for (auto &rec : reader) {
    res.push_back(std::move(rec));
  }
  CHECK(reader.atEnd());
  return res;
}

std::string getData(const Dict &d, const std::string &key) {
  return d.getVal<std::string>(key);
}
}  // namespace

TEST_CASE("SDRecordSupplier V2000") {
  SECTION("single record with data") {
    auto recs = readAll(v2000Block +
                        "> <NAME>\nethanol\n\n"
                        ">  <ID>  (1)\n42\n\n"
                        "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].molblock == v2000Block);
    CHECK(recs[0].sddata.keys().size() == 2);
    CHECK(getData(recs[0].sddata, "NAME") == "ethanol");
    CHECK(getData(recs[0].sddata, "ID") == "42");
    // the mol block can be parsed later
    std::unique_ptr<RWMol> m(MolBlockToMol(recs[0].molblock));
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 3);
  }
  SECTION("multiple records, CRLF line endings") {
    std::string text =
        v2000Block + "> <A>\n1\n\n$$$$\n" + v2000Block + "> <A>\n2\n\n$$$$\n";
    std::string crlf;
    for (auto c : text) {
      if (c == '\n') {
        crlf += '\r';
      }
      crlf += c;
    }
    auto recs = readAll(crlf);
    REQUIRE(recs.size() == 2);
    CHECK(recs[0].molblock == v2000Block);
    CHECK(getData(recs[0].sddata, "A") == "1");
    CHECK(getData(recs[1].sddata, "A") == "2");
  }
  SECTION("chemistry is not checked") {
    // five-valent carbon and an unknown element: fine, we don't parse it
    std::string block = R"CTAB(bad chemistry
     RDKit          2D

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 Xx  0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  5  0
M  END
)CTAB";
    auto recs = readAll(block + "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].molblock == block);
    CHECK(recs[0].sddata.keys().empty());
  }
  SECTION("old style block with no version on the counts line") {
    std::string block =
        "\n\n\n  1  0  0  0  0  0  0  0  0  0\n"
        "    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  "
        "0\nM  END\n";
    auto recs = readAll(block + "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].molblock == block);
  }
}

TEST_CASE("SDRecordSupplier V3000") {
  SECTION("basics") {
    auto recs = readAll(v3000Block + "> <NAME>\nmethanol\n\n$$$$\n" +
                        v2000Block + "$$$$\n");
    REQUIRE(recs.size() == 2);
    CHECK(recs[0].molblock == v3000Block);
    CHECK(getData(recs[0].sddata, "NAME") == "methanol");
    CHECK(recs[1].molblock == v2000Block);
    std::unique_ptr<RWMol> m(MolBlockToMol(recs[0].molblock));
    REQUIRE(m);
    CHECK(m->getNumAtoms() == 2);
  }
  SECTION("continuation lines, lower case keywords and nested blocks") {
    std::string block = R"CTAB(
  Mrv

  0  0  0  0  0  0  0  0  0  0999 V3000
M  V30 begin ctab
M  V30 COUNTS 2 1 1 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0 -
M  V30 CHG=1
M  V30 2 O 1 0 0 0
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 END BOND
M  V30 BEGIN SGROUP
M  V30 1 DAT 0 ATOMS=(1 1) FIELDNAME=foo -
M  V30 FIELDDATA="END CTAB"
M  V30 END SGROUP
M  V30 end ctab
M  END
)CTAB";
    auto recs = readAll(block + "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].molblock == block);
  }
  SECTION("rgroup blocks after the CTAB") {
    std::string block = v3000Block.substr(0, v3000Block.find("M  END")) +
                        "M  V30 BEGIN RGROUP 1\n"
                        "M  V30 RLOGIC 0 0 \"\"\n"
                        "M  V30 BEGIN CTAB\n"
                        "M  V30 COUNTS 0 0 0 0 0\n"
                        "M  V30 END CTAB\n"
                        "M  V30 END RGROUP\n"
                        "M  END\n";
    auto recs = readAll(block + "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].molblock == block);
  }
}

TEST_CASE("SDRecordSupplier data items") {
  SECTION("multi-line values") {
    auto recs = readAll(v2000Block +
                        "> <COMMENT>\nline one\nline two\n  indented\n\n"
                        "> <NEXT>\nvalue\n\n$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(getData(recs[0].sddata, "COMMENT") ==
          "line one\nline two\n  indented");
    CHECK(getData(recs[0].sddata, "NEXT") == "value");
  }
  SECTION("header styles") {
    auto recs = readAll(v2000Block +
                        ">  <with space> (MFCD0001)\na\n\n"
                        "> 25 <ID>\nb\n\n"
                        "> DT12 <OTHER> FROM ARCHIVES\nc\n\n"
                        "$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(getData(recs[0].sddata, "with space") == "a");
    CHECK(getData(recs[0].sddata, "ID") == "b");
    CHECK(getData(recs[0].sddata, "OTHER") == "c");
  }
  SECTION("data item without a label is skipped") {
    auto recs =
        readAll(v2000Block + "> 25\nignored\n\n> <KEPT>\nyes\n\n$$$$\n");
    REQUIRE(recs.size() == 1);
    CHECK(recs[0].sddata.keys() == std::vector<std::string>{"KEPT"});
  }
  SECTION("missing data: no data items, empty values") {
    auto recs = readAll(v2000Block + "$$$$\n" + v2000Block +
                        "> <EMPTY>\n\n> <LAST>\nvalue\n\n$$$$\n");
    REQUIRE(recs.size() == 2);
    CHECK(recs[0].sddata.keys().empty());
    CHECK(getData(recs[1].sddata, "EMPTY") == "");
    CHECK(getData(recs[1].sddata, "LAST") == "value");
  }
  SECTION("no blank line between the last value and $$$$") {
    // As in the SD mol suppliers, a value only ends at a blank line, so the
    // "$$$$" and the header of the next record become part of the value. The
    // counts line of the next record is then junk in the data section.
    std::string text = v2000Block + "> <A>\nvalue\n$$$$\n" + v2000Block +
                       "> <B>\nsecond\n\n$$$$\n";
    std::istringstream iss(text);
    SDRecordSupplier reader(iss);
    CHECK_THROWS_AS(reader.next(), FileParseException);
    CHECK(!reader.next());

    SDRecordSupplierParams params;
    params.strictParsing = false;
    auto recs = readAll(text, params);
    REQUIRE(recs.size() == 1);
    CHECK(getData(recs[0].sddata, "B") == "second");
    CHECK(getData(recs[0].sddata, "A") ==
          "value\n$$$$\nethanol\n     RDKit          2D");
  }
  SECTION("consistent with ForwardSDMolSupplier") {
    std::string text = v2000Block +
                       "> <A>\nx\n  y\n\n"
                       "> <B>\n\n"
                       ">  <C> (12)\n  z\n\n"
                       "$$$$\n";
    auto recs = readAll(text);
    REQUIRE(recs.size() == 1);
    auto iss = new std::istringstream(text);
    v2::FileParsers::ForwardSDMolSupplier suppl(iss, true);
    auto m = suppl.next();
    REQUIRE(m);
    for (const auto &key : {"A", "B", "C"}) {
      CHECK(getData(recs[0].sddata, key) == m->getProp<std::string>(key));
    }
  }
}

TEST_CASE("SDRecordSupplier end of input") {
  SECTION("empty input") {
    CHECK(readAll("").empty());
    CHECK(readAll("\n\n\n\n\n\n").empty());
  }
  SECTION("trailing blank lines") {
    auto recs = readAll(v2000Block + "$$$$\n\n\n\n\n\n\n");
    CHECK(recs.size() == 1);
  }
  SECTION("no newline after the final $$$$") {
    auto recs = readAll(v2000Block + "> <A>\n1\n\n$$$$");
    REQUIRE(recs.size() == 1);
    CHECK(getData(recs[0].sddata, "A") == "1");
  }
  SECTION("missing final terminator") {
    std::string text = v2000Block + "> <A>\n1\n\n";
    auto recs = readAll(text);
    REQUIRE(recs.size() == 1);
    CHECK(getData(recs[0].sddata, "A") == "1");

    SDRecordSupplierParams params;
    params.allowMissingFinalTerminator = false;
    std::istringstream iss(text);
    SDRecordSupplier reader(iss, params);
    CHECK_THROWS_AS(reader.next(), FileParseException);
    CHECK(reader.atEnd());
    CHECK(!reader.next());
  }
  SECTION("next() and line numbers") {
    std::istringstream iss(v2000Block + "$$$$\n" + v2000Block + "$$$$\n");
    SDRecordSupplier reader(iss);
    auto rec = reader.next();
    REQUIRE(rec);
    CHECK(rec->lineNum == 0);
    CHECK(reader.getCurrentLineNumber() == 11);
    rec = reader.next();
    REQUIRE(rec);
    CHECK(rec->lineNum == 11);
    CHECK(!reader.next());
    CHECK(reader.getCurrentNumRecords() == 2);
  }
}

namespace {
// reads all records, collecting the errors. Returns the values of the "ID"
// data item for the records that could be read.
std::vector<std::string> readWithErrors(
    const std::string &text, std::vector<std::string> &errors,
    const SDRecordSupplierParams &params = {}) {
  std::istringstream iss(text);
  SDRecordSupplier reader(iss, params);
  std::vector<std::string> ids;
  while (true) {
    try {
      auto rec = reader.next();
      if (!rec) {
        break;
      }
      ids.push_back(getData(rec->sddata, "ID"));
    } catch (const FileParseException &e) {
      errors.push_back(e.what());
    }
  }
  return ids;
}
std::string good(const std::string &id) {
  return v2000Block + "> <ID>\n" + id + "\n\n$$$$\n";
}
}  // namespace

TEST_CASE("SDRecordSupplier malformed records") {
  using Catch::Matchers::ContainsSubstring;
  std::vector<std::string> errors;

  SECTION("missing M  END") {
    auto noEnd = v2000Block.substr(0, v2000Block.find("M  END"));
    auto ids = readWithErrors(
        good("1") + noEnd + "> <ID>\nx\n\n$$$$\n" + good("3"), errors);
    CHECK(ids == std::vector<std::string>{"1", "3"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("M  END not found"));
    CHECK_THAT(errors[0], ContainsSubstring("line 27"));
  }
  SECTION("truncated header") {
    auto ids = readWithErrors(good("1") + "name\n\n$$$$\n" + good("3"), errors);
    CHECK(ids == std::vector<std::string>{"1", "3"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("header block"));
  }
  SECTION("empty record") {
    auto ids = readWithErrors(good("1") + "$$$$\n" + good("3"), errors);
    CHECK(ids == std::vector<std::string>{"1", "3"});
    CHECK(errors.size() == 1);
  }
  SECTION("end of input inside the mol block") {
    auto ids = readWithErrors(
        good("1") + v2000Block.substr(0, v2000Block.find("  1  2")), errors);
    CHECK(ids == std::vector<std::string>{"1"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("end of input before M  END"));
  }
  SECTION("bad CTAB version") {
    std::string block = v2000Block;
    block.replace(block.find("V2000"), 5, "V4000");
    auto ids =
        readWithErrors(block + "> <ID>\n1\n\n$$$$\n" + good("2"), errors);
    CHECK(ids == std::vector<std::string>{"2"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("Unsupported CTAB version"));

    // non-strict parsing treats it as V2000
    errors.clear();
    SDRecordSupplierParams params;
    params.strictParsing = false;
    ids = readWithErrors(block + "> <ID>\n1\n\n$$$$\n" + good("2"), errors,
                         params);
    CHECK(ids == std::vector<std::string>{"1", "2"});
    CHECK(errors.empty());
  }
  SECTION("V3000 problems") {
    auto replaced = [](const std::string &from, const std::string &to) {
      auto res = v3000Block;
      res.replace(res.find(from), from.size(), to);
      return res + "> <ID>\nbad\n\n$$$$\n";
    };
    std::vector<std::pair<std::string, std::string>> cases{
        {replaced("M  V30 END CTAB\n", ""), "before END CTAB"},
        {replaced("M  V30 END BOND\n", ""), "END CTAB found where END BOND"},
        {replaced("M  V30 BEGIN CTAB\n", ""), "BEGIN CTAB line not found"},
        {replaced("M  V30 2 O", "2 O"), "does not start with 'M  V30 '"},
        {replaced("M  V30 END CTAB\n", "M  V30 END CTAB\nM  V30 END ATOM\n"),
         "without a matching BEGIN"},
        {replaced("M  V30 END CTAB\n", "M  V30 END CTAB -\n"),
         "continuation line is followed by M  END"},
        {replaced("M  END\n", ""), "does not start with 'M  V30 '"},
    };
    for (const auto &[block, msg] : cases) {
      errors.clear();
      auto ids = readWithErrors(good("1") + block + good("3"), errors);
      CHECK(ids == std::vector<std::string>{"1", "3"});
      REQUIRE(errors.size() == 1);
      CHECK_THAT(errors[0], ContainsSubstring(msg));
    }
  }
  SECTION("junk in the data section") {
    std::string text = good("1") + v2000Block +
                       "junk before the data\n> <ID>\n2\n\n$$$$\n" + good("3");
    auto ids = readWithErrors(text, errors);
    CHECK(ids == std::vector<std::string>{"1", "3"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("parsing data fields"));
    CHECK_THAT(errors[0], ContainsSubstring("line 25"));

    // non-strict: the junk is ignored, as in the SD suppliers
    errors.clear();
    SDRecordSupplierParams params;
    params.strictParsing = false;
    ids = readWithErrors(text, errors, params);
    CHECK(ids == std::vector<std::string>{"1", "2", "3"});
    CHECK(errors.empty());
  }
  SECTION("unterminated data header at end of input") {
    auto ids = readWithErrors(good("1") + v2000Block + "> 25\nfoo", errors);
    CHECK(ids == std::vector<std::string>{"1"});
    REQUIRE(errors.size() == 1);
    CHECK_THAT(errors[0], ContainsSubstring("End of data field name"));
  }
}

TEST_CASE("SDRecordSupplier agrees with ForwardSDMolSupplier on test files") {
  std::string rdbase = getenv("RDBASE");
  for (const auto &fname :
       {"/Code/GraphMol/FileParsers/test_data/NCI_aids_few.sdf",
        "/Code/GraphMol/FileParsers/test_data/esters.sdf",
        "/Code/GraphMol/FileParsers/test_data/github88.v3k.sdf"}) {
    INFO(fname);
    std::ifstream inf(rdbase + fname);
    REQUIRE(inf);
    SDRecordSupplier reader(inf);
    std::vector<SDRecord> recs;
    for (auto &rec : reader) {
      recs.push_back(std::move(rec));
    }

    v2::FileParsers::ForwardSDMolSupplier suppl(
        new std::ifstream(rdbase + fname), true);
    size_t nMols = 0;
    while (!suppl.atEnd()) {
      auto m = suppl.next();
      if (!m) {
        continue;
      }
      REQUIRE(nMols < recs.size());
      const auto &[linenum, molBlock, sdData] = recs[nMols];
      std::unique_ptr<RWMol> m2(MolBlockToMol(molBlock));
      REQUIRE(m2);
      CHECK(m2->getNumAtoms() == m->getNumAtoms());
      for (const auto &key : sdData.keys()) {
        CHECK(getData(sdData, key) == m->getProp<std::string>(key));
      }
      ++nMols;
    }
    CHECK(nMols == recs.size());
    CHECK(nMols > 0);
  }
}

TEST_CASE("ForwardSDMolSupplier data items without a label") {
  SECTION("data items without a label are skipped") {
    std::string text = v2000Block + "> 25\nignored\n\n> <KEPT>\nyes\n\n$$$$\n" +
                       v2000Block + "$$$$\n";
    v2::FileParsers::ForwardSDMolSupplier suppl(new std::istringstream(text),
                                                true);
    auto m = suppl.next();
    REQUIRE(m);
    CHECK(m->getProp<std::string>("KEPT") == "yes");
    m = suppl.next();
    REQUIRE(m);
    CHECK(!m->hasProp("KEPT"));
  }
}
