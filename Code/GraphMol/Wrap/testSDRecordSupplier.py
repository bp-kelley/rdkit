#
#  Copyright (C) 2026 Brian Kelley and other RDKit contributors
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
import gc
import gzip
import io
import os
import tempfile
import unittest

from rdkit import Chem, RDConfig

testDataDir = os.path.join(RDConfig.RDBaseDir, 'Code', 'GraphMol', 'FileParsers', 'test_data')

ethanol = """ethanol
     RDKit          2D

  3  2  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.7500    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
  2  3  1  0
M  END
"""

methanolV3K = """methanol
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
"""


def record(molBlock, **data):
  res = molBlock
  for k, v in data.items():
    res += f'> <{k}>\n{v}\n\n'
  return res + '$$$$\n'


class TestSDRecordSupplier(unittest.TestCase):

  def testBasics(self):
    text = record(ethanol, ID='1', NAME='ethanol') + record(methanolV3K, ID='2',
                                                             COMMENT='line one\nline two')
    suppl = Chem.SDRecordSupplier(io.BytesIO(text.encode()))
    recs = list(suppl)
    self.assertTrue(suppl.atEnd())
    self.assertEqual(suppl.GetCurrentNumRecords(), 2)
    self.assertEqual(len(recs), 2)

    lineNum, molBlock, sdData = recs[0]
    self.assertEqual(lineNum, 0)
    self.assertEqual(molBlock, ethanol)
    self.assertEqual(sdData, {'ID': '1', 'NAME': 'ethanol'})

    lineNum, molBlock, sdData = recs[1]
    self.assertEqual(lineNum, 17)
    self.assertEqual(molBlock, methanolV3K)
    self.assertEqual(sdData, {'ID': '2', 'COMMENT': 'line one\nline two'})
    self.assertEqual(Chem.MolFromMolBlock(molBlock).GetNumAtoms(), 2)

  def testChemistryIsNotParsed(self):
    bad = ethanol.replace(' O ', ' Xx').replace('  1  2  1', '  1  2  5')
    recs = list(Chem.SDRecordSupplier(io.BytesIO(record(bad, ID='x').encode())))
    self.assertEqual(len(recs), 1)
    self.assertEqual(recs[0][1], bad)

  def testMalformedRecords(self):
    noEnd = ethanol.replace('M  END\n', '')
    text = record(ethanol, ID='1') + record(noEnd, ID='2') + record(ethanol, ID='3')
    suppl = Chem.SDRecordSupplier(io.BytesIO(text.encode()))
    ids = []
    errors = []
    while True:
      try:
        ids.append(next(suppl)[2]['ID'])
      except StopIteration:
        break
      except RuntimeError as e:
        errors.append(str(e))
    self.assertEqual(ids, ['1', '3'])
    self.assertEqual(len(errors), 1)
    self.assertIn('M  END not found', errors[0])

  def testParams(self):
    junk = ethanol + 'junk\n> <ID>\n1\n\n$$$$\n'
    with self.assertRaises(RuntimeError):
      list(Chem.SDRecordSupplier(io.BytesIO(junk.encode())))
    recs = list(Chem.SDRecordSupplier(io.BytesIO(junk.encode()), strictParsing=False))
    self.assertEqual(recs[0][2], {'ID': '1'})

    unterminated = (ethanol + '> <ID>\n1\n\n').encode()
    self.assertEqual(len(list(Chem.SDRecordSupplier(io.BytesIO(unterminated)))), 1)
    with self.assertRaises(RuntimeError):
      list(Chem.SDRecordSupplier(io.BytesIO(unterminated), allowMissingFinalTerminator=False))

  def testAgreesWithForwardSDMolSupplier(self):
    for fname in ('NCI_aids_few.sdf', 'esters.sdf', 'github88.v3k.sdf'):
      fname = os.path.join(testDataDir, fname)
      recs = list(Chem.SDRecordSupplier(fname))
      mols = [m for m in Chem.ForwardSDMolSupplier(fname) if m is not None]
      self.assertEqual(len(recs), len(mols), fname)
      for (_, molBlock, sdData), mol in zip(recs, mols):
        self.assertEqual(Chem.MolFromMolBlock(molBlock).GetNumAtoms(), mol.GetNumAtoms())
        for k, v in sdData.items():
          self.assertEqual(mol.GetProp(k), v)

  def testFileObjects(self):
    fname = os.path.join(testDataDir, 'NCI_aids_few.sdf')
    expected = list(Chem.SDRecordSupplier(fname))
    self.assertGreater(len(expected), 0)
    with open(fname, 'rb') as inf:
      self.assertEqual(list(Chem.SDRecordSupplier(inf)), expected)
    with open(fname, 'rb') as inf:
      data = inf.read()
    self.assertEqual(list(Chem.SDRecordSupplier(gzip.GzipFile(fileobj=io.BytesIO(gzip.compress(data))))),
                     expected)

    # text mode file objects are rejected, as for ForwardSDMolSupplier
    with self.assertRaises(ValueError):
      Chem.SDRecordSupplier(io.StringIO(data.decode()))
    with self.assertRaises(OSError):
      Chem.SDRecordSupplier(os.path.join(testDataDir, 'does_not_exist.sdf'))

  def testAsBytes(self):
    text = record(ethanol, ID='1', NAME='\u30a8\u30bf\u30ce\u30fc\u30eb')  # Japanese, UTF-8
    recs = list(Chem.SDRecordSupplier(io.BytesIO(text.encode()), asBytes=True))
    self.assertEqual(len(recs), 1)
    lineNum, molBlock, sdData = recs[0]
    self.assertEqual(molBlock, ethanol.encode())
    self.assertEqual(sdData, {b'ID': b'1', b'NAME': '\u30a8\u30bf\u30ce\u30fc\u30eb'.encode()})
    # UTF-8 also works as str
    recs = list(Chem.SDRecordSupplier(io.BytesIO(text.encode())))
    self.assertEqual(recs[0][2]['NAME'], '\u30a8\u30bf\u30ce\u30fc\u30eb')

    # data that is not valid UTF-8 (Shift-JIS and Latin-1 here)
    name = 'エタノール'.encode('shift_jis')
    data = (ethanol.replace('ethanol', 'caf\u00e9', 1).encode('latin-1') + b'> <NAME>\n' + name +
            b'\n\n$$$$\n' + record(ethanol, NAME='ok').encode())
    recs = list(Chem.SDRecordSupplier(io.BytesIO(data), asBytes=True))
    self.assertEqual(len(recs), 2)
    self.assertTrue(recs[0][1].startswith(b'caf\xe9\n'))
    self.assertEqual(recs[0][2][b'NAME'], name)
    self.assertEqual(recs[0][2][b'NAME'].decode('shift_jis'), 'エタノール')

    # as str the bad record raises, but reading can continue
    suppl = Chem.SDRecordSupplier(io.BytesIO(data))
    with self.assertRaises(UnicodeDecodeError):
      next(suppl)
    self.assertEqual(next(suppl)[2], {'NAME': 'ok'})
    with self.assertRaises(StopIteration):
      next(suppl)

    # works for file names too
    with tempfile.TemporaryDirectory() as tmpdir:
      fname = os.path.join(tmpdir, 'latin1.sdf')
      with open(fname, 'wb') as outf:
        outf.write(data)
      self.assertEqual(list(Chem.SDRecordSupplier(fname, asBytes=True)), recs)

  def testFileObjectLifetime(self):
    # the supplier keeps the file object alive
    text = (record(ethanol, ID='1') + record(ethanol, ID='2')).encode()
    suppl = Chem.SDRecordSupplier(io.BytesIO(text))
    gc.collect()
    self.assertEqual([r[2]['ID'] for r in suppl], ['1', '2'])

    # the iterator keeps the supplier alive
    it = iter(Chem.SDRecordSupplier(io.BytesIO(text)))
    gc.collect()
    self.assertEqual([r[2]['ID'] for r in it], ['1', '2'])

  def testContextManagerAndClose(self):
    text = (record(ethanol, ID='1') + record(ethanol, ID='2')).encode()
    with Chem.SDRecordSupplier(io.BytesIO(text)) as suppl:
      self.assertEqual(next(suppl)[2]['ID'], '1')
    # closed: the input is released and iteration stops
    self.assertTrue(suppl.atEnd())
    self.assertEqual(list(suppl), [])
    suppl.close()

    suppl = Chem.SDRecordSupplier(io.BytesIO(text))
    self.assertEqual(suppl.GetCurrentLineNumber(), 0)
    next(suppl)
    self.assertEqual(suppl.GetCurrentLineNumber(), 14)


if __name__ == '__main__':
  unittest.main()
