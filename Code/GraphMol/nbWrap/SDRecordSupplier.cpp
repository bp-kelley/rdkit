//
//  Copyright (C) 2026 Brian Kelley and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#define NO_IMPORT_ARRAY

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include <fstream>
#include <memory>
#include <sstream>
#include <string>

// ours
#include <RDGeneral/BadFileException.h>
#include <RDGeneral/FileParseException.h>
#include <GraphMol/FileParsers/SDRecordSupplier.h>
#include <RDBoost/python_streambuf_nb.h>
#include "ContextManagers.h"

namespace nb = nanobind;
using namespace nb::literals;

using boost_adaptbx::python::streambuf;
namespace {
using RDKit::v2::FileParsers::SDRecordSupplier;
using RDKit::v2::FileParsers::SDRecordSupplierParams;

SDRecordSupplierParams makeParams(bool strictParsing,
                                  bool allowMissingFinalTerminator) {
  SDRecordSupplierParams params;
  params.strictParsing = strictParsing;
  params.allowMissingFinalTerminator = allowMissingFinalTerminator;
  return params;
}

// SDRecordSupplier only holds a reference to its stream, so this class owns
// the stream (and, for Python file objects, the streambuf adapting it) and
// keeps them alive as long as the supplier.
// The members are destroyed in reverse order: supplier, stream, streambuf.
class PySDRecordSupplier {
 public:
  PySDRecordSupplier(nb::object fileobj, bool strictParsing,
                     bool allowMissingFinalTerminator) {
    dp_streambuf.reset(new streambuf(fileobj, 'b'));
    dp_inStream.reset(new streambuf::istream(*dp_streambuf));
    dp_supplier.reset(new SDRecordSupplier(
        *dp_inStream, makeParams(strictParsing, allowMissingFinalTerminator)));
  }
  PySDRecordSupplier(const std::string &filename, bool strictParsing,
                     bool allowMissingFinalTerminator) {
    auto inStream =
        std::make_unique<std::ifstream>(filename, std::ios_base::binary);
    if (!(*inStream) || inStream->bad()) {
      std::ostringstream errout;
      errout << "Bad input file " << filename;
      throw RDKit::BadFileException(errout.str());
    }
    dp_inStream = std::move(inStream);
    dp_supplier.reset(new SDRecordSupplier(
        *dp_inStream, makeParams(strictParsing, allowMissingFinalTerminator)));
  }

  nb::tuple next() {
    if (!dp_supplier) {
      throw nb::stop_iteration("the supplier has been closed");
    }
    // a malformed record raises a RuntimeError; the supplier has already
    // moved on to the next record, so iteration can continue
    auto rec = dp_supplier->next();
    if (!rec) {
      throw nb::stop_iteration();
    }
    nb::dict sdData;
    for (const auto &key : rec->sddata.keys()) {
      sdData[nb::str(key.c_str(), key.size())] =
          rec->sddata.getVal<std::string>(key);
    }
    return nb::make_tuple(rec->lineNum, rec->molblock, sdData);
  }

  bool atEnd() const { return !dp_supplier || dp_supplier->atEnd(); }
  unsigned int getCurrentLineNumber() const {
    return dp_supplier ? dp_supplier->getCurrentLineNumber() : 0;
  }
  std::size_t getCurrentNumRecords() const {
    return dp_supplier ? dp_supplier->getCurrentNumRecords() : 0;
  }

  //! releases the supplier and the stream (and with them the file object)
  void close() {
    dp_supplier.reset();
    dp_inStream.reset();
    dp_streambuf.reset();
  }

 private:
  std::unique_ptr<streambuf> dp_streambuf;
  std::unique_ptr<std::istream> dp_inStream;
  std::unique_ptr<SDRecordSupplier> dp_supplier;
};

PySDRecordSupplier *SDRecordSupplIter(PySDRecordSupplier *self) { return self; }
}  // namespace

namespace RDKit {

std::string sdRecordSupplierClassDoc =
    R"DOC(A class which supplies the records of an SD file without parsing the molecules.

  Each record is returned as a tuple (lineNum, molBlock, sdData):
    - lineNum: the (0-based) line number of the first line of the record
    - molBlock: the text of the mol block, up to and including "M  END"
    - sdData: a dict mapping SD data labels to their (string) values

  Only the record syntax is checked: the end of the mol block (including the
  V3000 BEGIN/END block structure), the SD data items and the "$$$$" record
  terminator. A malformed record raises a RuntimeError; the supplier skips to
  the next record, so reading can continue afterwards.

  The input can be a file name, or a file-like object opened in binary mode
  (e.g. open('in.sdf', 'rb'), gzip.open('in.sdf.gz') or io.BytesIO).

  Usage examples:

    >>> suppl = SDRecordSupplier('in.sdf')
    >>> for lineNum, molBlock, sdData in suppl:
    ...   print(sdData.get('ID'))

    >>> with SDRecordSupplier(gzip.open('in.sdf.gz')) as suppl:
    ...   records = list(suppl)

)DOC";

struct sdrecordsup_wrap {
  static void wrap(nb::module_ &m) {
    nb::class_<PySDRecordSupplier>(m, "SDRecordSupplier",
                                   sdRecordSupplierClassDoc.c_str())
        .def(nb::init<const std::string &, bool, bool>(), "filename"_a,
             "strictParsing"_a = true, "allowMissingFinalTerminator"_a = true)
        .def(nb::init<nb::object, bool, bool>(), "fileobj"_a,
             "strictParsing"_a = true, "allowMissingFinalTerminator"_a = true,
             nb::keep_alive<1, 2>())
        .def("__enter__",
             (PySDRecordSupplier * (*)(PySDRecordSupplier *)) & MolIOEnter,
             nb::rv_policy::reference_internal)
        .def("__exit__",
             (bool (*)(PySDRecordSupplier *, nb::object, nb::object,
                       nb::object)) &
                 MolIOExit,
             "excType"_a = nb::none(), "excValue"_a = nb::none(),
             "traceback"_a = nb::none())
        .def("__iter__", &SDRecordSupplIter, nb::rv_policy::reference_internal)
        .def(
            "__next__", &PySDRecordSupplier::next,
            R"DOC(Returns the next record as a (lineNum, molBlock, sdData) tuple.
  Raises StopIteration at the end of the input and RuntimeError for a malformed record.
)DOC")
        .def("atEnd", &PySDRecordSupplier::atEnd,
             R"DOC(Returns whether or not we have hit the end of the input.
)DOC")
        .def("GetCurrentLineNumber", &PySDRecordSupplier::getCurrentLineNumber,
             R"DOC(Returns the number of lines read so far.
)DOC")
        .def("GetCurrentNumRecords", &PySDRecordSupplier::getCurrentNumRecords,
             R"DOC(Returns the number of records returned so far.
)DOC")
        .def("close", &PySDRecordSupplier::close,
             R"DOC(Closes the supplier and releases the input.
)DOC");
  };
};
}  // namespace RDKit

void wrap_sdrecordsupplier(nb::module_ &m) { RDKit::sdrecordsup_wrap::wrap(m); }
