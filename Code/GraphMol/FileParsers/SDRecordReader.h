//
//  Copyright (C) 2026 RDKit contributors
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

struct RDKIT_FILEPARSERS_EXPORT SDRecordReaderParams {
  //! Controls the handling of syntax problems that RDKit's mol file parser
  //! only rejects when parsing strictly: an invalid or unsupported CTAB
  //! version on the counts line, and text in the data section that is not
  //! part of a data item (see ForwardSDMolSupplier).
  bool strictParsing = true;
  //! If true, a final record that reaches the end of the input without a
  //! "$$$$" terminator is accepted (this matches the behavior of the SD mol
  //! suppliers). If false, it is reported as a FileParseException.
  bool allowMissingFinalTerminator = true;
};

//! A single SD record: the mol block and the SD data items that follow it
using SDRecord = std::pair<std::string, Dict>;

//! Reads the records of an SD file without parsing the chemistry.
/*!
  Each record is returned as a pair of the mol block (header, counts line,
  CTAB and the \c "M  END" line, with line endings normalized to \c '\n') and
  a Dict holding the SD data items as \c std::string values.

  Only the syntax needed to split the file into records is checked:
    - the mol block must have a header block and counts line and must be
      terminated by an \c "M  END" line before \c "$$$$" or the end of input
    - V3000 mol blocks (\c "V3000" on the counts line) must consist of
      \c "M  V30 " lines (continuation lines are supported), must contain a
      \c "BEGIN CTAB" / \c "END CTAB" section and every \c "BEGIN X" must be
      closed by a matching \c "END X" before \c "M  END"
    - the SD data items are read with the same rules the SD mol suppliers use
    - each record must end with a \c "$$$$" line (see
      SDRecordReaderParams::allowMissingFinalTerminator)

  When a record is malformed, next() throws a FileParseException after
  skipping ahead past the next \c "$$$$" line, so reading can continue with
  the following record.

  Usage:
  \code
    std::ifstream inf("file.sdf");
    SDRecordReader reader(inf);
    for (auto &[molBlock, sdData] : reader) {
      ...
    }
    // or
    while (auto rec = reader.next()) {
      ...
    }
  \endcode
*/
class RDKIT_FILEPARSERS_EXPORT SDRecordReader {
 public:
  explicit SDRecordReader(std::istream &inStream,
                          const SDRecordReaderParams &params = {});

  SDRecordReader(const SDRecordReader &) = delete;
  SDRecordReader &operator=(const SDRecordReader &) = delete;

  //! returns the next record, or std::nullopt once the input is exhausted
  /*!
    Throws a FileParseException if the record is malformed. The reader is
    left at the start of the following record, so next() can be called again.
  */
  std::optional<SDRecord> next();

  //! returns whether or not the end of the input has been reached
  bool atEnd() const { return df_end; }

  //! returns the number of lines read so far
  unsigned int getLineNumber() const { return d_line; }

  //! returns the line number (1-based) of the first line of the most recent
  //! record returned (or rejected) by next()
  unsigned int getRecordStartLine() const { return d_recordStartLine; }

  //! returns the number of records returned so far
  std::size_t getNumRecordsRead() const { return d_numRecords; }

  //! single pass input iterator over the remaining records
  class iterator {
   public:
    using iterator_category = std::input_iterator_tag;
    using value_type = SDRecord;
    using difference_type = std::ptrdiff_t;
    using pointer = SDRecord *;
    using reference = SDRecord &;

    iterator() = default;
    explicit iterator(SDRecordReader *reader) : dp_reader(reader) { advance(); }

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
    SDRecordReader *dp_reader = nullptr;
    std::optional<SDRecord> d_current;
  };

  iterator begin() { return iterator(this); }
  iterator end() { return iterator(); }

 private:
  bool readMolBlock(std::string &molBlock);
  void skipToNextRecord();

  std::istream *dp_inStream = nullptr;
  SDRecordReaderParams d_params;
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
