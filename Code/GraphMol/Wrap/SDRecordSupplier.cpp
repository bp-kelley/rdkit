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

#include <RDBoost/python.h>

#include <fstream>
#include <memory>
#include <sstream>
#include <string>

// ours
#include <RDGeneral/BadFileException.h>
#include <GraphMol/FileParsers/SDRecordSupplier.h>
#include <RDBoost/python_streambuf.h>
#include "ContextManagers.h"

namespace python = boost::python;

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
  PySDRecordSupplier(python::object &fileobj, bool strictParsing,
                     bool allowMissingFinalTerminator, bool asBytes)
      : df_asBytes(asBytes) {
    dp_streambuf.reset(new streambuf(fileobj, 'b'));
    dp_inStream.reset(new streambuf::istream(*dp_streambuf));
    dp_supplier.reset(new SDRecordSupplier(
        *dp_inStream, makeParams(strictParsing, allowMissingFinalTerminator)));
  }
  PySDRecordSupplier(streambuf &input, bool strictParsing,
                     bool allowMissingFinalTerminator, bool asBytes)
      : df_asBytes(asBytes) {
    // the streambuf is owned by Python, with_custodian_and_ward keeps it alive
    dp_inStream.reset(new streambuf::istream(input));
    dp_supplier.reset(new SDRecordSupplier(
        *dp_inStream, makeParams(strictParsing, allowMissingFinalTerminator)));
  }
  PySDRecordSupplier(const std::string &filename, bool strictParsing,
                     bool allowMissingFinalTerminator, bool asBytes)
      : df_asBytes(asBytes) {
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

  python::tuple next() {
    if (!dp_supplier) {
      PyErr_SetString(PyExc_StopIteration, "the supplier has been closed");
      python::throw_error_already_set();
    }
    // a malformed record raises a RuntimeError; the supplier has already
    // moved on to the next record, so iteration can continue
    auto rec = dp_supplier->next();
    if (!rec) {
      PyErr_SetString(PyExc_StopIteration, "End of records");
      python::throw_error_already_set();
    }
    python::dict sdData;
    for (const auto &key : rec->sddata.keys()) {
      sdData[toPython(key)] = toPython(rec->sddata.getVal<std::string>(key));
    }
    return python::make_tuple(rec->lineNum, toPython(rec->molblock), sdData);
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
  // returns bytes or a (UTF-8 decoded) str depending on df_asBytes
  python::object toPython(const std::string &text) const {
    if (df_asBytes) {
      return python::object(python::handle<>(
          PyBytes_FromStringAndSize(text.data(), text.size())));
    }
    return python::object(text);
  }

  bool df_asBytes = false;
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

  By default the mol block and the SD data labels and values are decoded as
  UTF-8 (a record that is not valid UTF-8 raises UnicodeDecodeError). Pass
  asBytes=True to get them as the raw bytes from the file instead.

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
  static void wrap() {
    python::class_<PySDRecordSupplier, boost::noncopyable>(
        "SDRecordSupplier", sdRecordSupplierClassDoc.c_str(), python::no_init)
        .def(python::init<python::object &, bool, bool, bool>(
            (python::arg("self"), python::arg("fileobj"),
             python::arg("strictParsing") = true,
             python::arg("allowMissingFinalTerminator") = true,
             python::arg("asBytes") =
                 false))[python::with_custodian_and_ward_postcall<0, 2>()])
        .def(python::init<streambuf &, bool, bool, bool>(
            (python::arg("self"), python::arg("streambuf"),
             python::arg("strictParsing") = true,
             python::arg("allowMissingFinalTerminator") = true,
             python::arg("asBytes") =
                 false))[python::with_custodian_and_ward_postcall<0, 2>()])
        .def(python::init<std::string, bool, bool, bool>(
            (python::arg("self"), python::arg("filename"),
             python::arg("strictParsing") = true,
             python::arg("allowMissingFinalTerminator") = true,
             python::arg("asBytes") = false)))
        .def("__enter__",
             (PySDRecordSupplier * (*)(PySDRecordSupplier *)) & MolIOEnter,
             python::return_internal_reference<>())
        .def("__exit__", (bool (*)(PySDRecordSupplier *, python::object,
                                   python::object, python::object)) &
                             MolIOExit)
        .def("__iter__", &SDRecordSupplIter,
             python::return_internal_reference<1>(), python::args("self"))
        .def("__next__", &PySDRecordSupplier::next, python::args("self"),
             "Returns the next record as a (lineNum, molBlock, sdData) "
             "tuple.\n  Raises StopIteration at the end of the input and "
             "RuntimeError for a malformed record.\n")
        .def("atEnd", &PySDRecordSupplier::atEnd, python::args("self"),
             "Returns whether or not we have hit the end of the input.\n")
        .def("GetCurrentLineNumber", &PySDRecordSupplier::getCurrentLineNumber,
             python::args("self"), "Returns the number of lines read so far.\n")
        .def("GetCurrentNumRecords", &PySDRecordSupplier::getCurrentNumRecords,
             python::args("self"),
             "Returns the number of records returned so far.\n")
        .def("close", &PySDRecordSupplier::close, python::args("self"),
             "Closes the supplier and releases the input.\n");
  };
};
}  // namespace RDKit

void wrap_sdrecordsupplier() { RDKit::sdrecordsup_wrap::wrap(); }
