//
//  Copyright (C) 2026 Brian Kelley
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDGeneral/export.h>
#ifndef RD_SDRECORDREADER_H
#define RD_SDRECORDREADER_H

#include <RDGeneral/Dict.h>

#include <cstddef>
#include <iostream>
#include <iterator>
#include <optional>
#include <string>
#include <utility>

namespace RDKit {
namespace v2 {
namespace FileParsers {

struct RDKIT_FILEPARSERS_EXPORT SDRecordSupplierParams {
  //! Verify count lines and CTAB block ends (not chemistry or ctabs)
  bool strictParsing = true;
  //! If true, missing final terminators are not errors
  //!  this is the same as theother SDMolSuppliers
  bool allowMissingFinalTerminator = true;
};

struct SDRecord {
  uint64_t lineNum;
  std::string molblock;
  Dict sddata;
};

//! Returns the text of the CTAB/MolBlock and the SDData
//!  Molecules are not parsed for chemical validity
/*!
  Each record is returned as a pair of the mol block (string) and
  SDData RDKit::Dict

  Molecule are not parsed or sanitized.
  
  Notes:
    - returned lineNums are 0 indexed but reported as 1-indexed in the parser
    - the mol block must have a header block and counts line and must be
      terminated by an \c "M  END" line before \c "$$$$" (or file end, see
      SDRecordSupplierParams::allowMissingFinalTerminator)
    - Count lines and MolBlock terminators must exist (see
      SDRecordSupplierParams::strictParsing)
    - the SD data items are read with SDMolSupplier into Dicts

  When a record is malformed, next() throws a FileParseException and
  skips to the next record.

  Usage:
  
  \code
    std::ifstream inf("file.sdf");
    SDRecordSupplier reader(inf);
    for (auto &[lineNum, molBlock, sdData] : reader) {
      ...
    }
    // or
    while (auto rec = reader.next()) {
      ...
    }
  \endcode
*/
class RDKIT_FILEPARSERS_EXPORT SDRecordSupplier {
 public:
  explicit SDRecordSupplier(std::istream &inStream,
                          const SDRecordSupplierParams &params = {});

  SDRecordSupplier(const SDRecordSupplier &) = delete;
  SDRecordSupplier &operator=(const SDRecordSupplier &) = delete;

  //! returns the next record, or std::nullopt if the stream is empty
  /*!
    Throws a FileParseException if the record is malformed moving to the
    next record if available.
  */
  std::optional<SDRecord> next();

  //! returns True if the stream is exhausted
  bool atEnd() const { return df_end; }

  //! returns the current line number
  unsigned int getCurrentLineNumber() const { return d_line; }

  //! returns the number of records read so far
  std::size_t getCurrentNumRecords() const { return d_numRecords; }

  //! single pass input iterator over the remaining records
  class iterator {
   public:
    using iterator_category = std::input_iterator_tag;
    using value_type = SDRecord;
    using difference_type = std::ptrdiff_t;
    using pointer = SDRecord *;
    using reference = SDRecord &;

    iterator() = default;
    explicit iterator(SDRecordSupplier *reader) : dp_reader(reader) { advance(); }

    reference operator*() { return *d_current; }
    pointer operator->() { return &*d_current; }
    iterator &operator++() {
      advance();
      return *this;
    }
    void operator++(int) { advance(); }

    bool operator==(const iterator &other) const {
      return dp_reader == other.dp_reader;
    }
    bool operator!=(const iterator &other) const { return !(*this == other); }

   private:
    void advance() {
      d_current = dp_reader->next();
      if (!d_current) {
        dp_reader = nullptr;
      }
    }
    SDRecordSupplier *dp_reader = nullptr;
    std::optional<SDRecord> d_current;
  };

  iterator begin() { return iterator(this); }
  iterator end() { return iterator(); }

 private:
  bool readMolBlock(std::string &molBlock);
  void skip();

  std::istream *dp_inStream = nullptr;
  SDRecordSupplierParams d_params;
  unsigned int d_line = 0;
  unsigned int d_recordStartLine = 0;
  std::size_t d_numRecords = 0;
  bool df_end = false;
  bool df_skipNeeded = true;
};

}  // namespace FileParsers
}  // namespace v2
}  // namespace RDKit
#endif
