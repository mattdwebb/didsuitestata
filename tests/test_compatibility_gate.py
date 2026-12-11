"""Regression checks for missing rows, numerical drift, and stale evidence."""
import csv,importlib.util,tempfile,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('compat',ROOT/'tools/upstream_compatibility.py')
compat=importlib.util.module_from_spec(spec); spec.loader.exec_module(compat)

class CompatibilityGate(unittest.TestCase):
    def test_wrapped_and_case_variant_paths_are_sanitized(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory).resolve()
            raw=root.as_posix()+"/tests/example.do"
            cut=max(1,len(raw)//2)
            transcript=raw[:cut]+"\n> "+raw[cut:]+"\n"+raw.upper()+"\nestimate = 1.2345\n"
            clean=compat.sanitize_transcript(transcript,[(root,"$REPO")])
            self.assertNotIn(str(root).lower(),clean.lower())
            self.assertNotIn(root.as_posix().lower(),clean.lower())
            self.assertEqual(clean.count("$REPO"),2)
            self.assertIn("estimate = 1.2345",clean)
    def write(self,path,rows):
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['family','design','adjusted','effects','deletion','metric','actual']);w.writeheader();w.writerows(rows)
    def rows(self):
        return [dict(zip(['family','design','adjusted','effects','deletion','metric'],k),actual=v) for k,v in compat.expected_rows(ROOT).items()]
    def test_reference_shape_and_zero_diff(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);self.write(p/'actual.csv',self.rows())
            self.assertEqual(compat.compare(ROOT,p/'actual.csv',p/'diff.csv')['values'],422)
    def test_missing_rows_fail(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);self.write(p/'actual.csv',self.rows()[:-1])
            with self.assertRaisesRegex(ValueError,'Missing/extra'):compat.compare(ROOT,p/'actual.csv',p/'diff.csv')
    def test_numeric_drift_is_actionable(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);rows=self.rows();rows[0]['actual']+=.1;self.write(p/'actual.csv',rows)
            with self.assertRaisesRegex(ValueError,'numerical mismatches'):compat.compare(ROOT,p/'actual.csv',p/'diff.csv')
            self.assertIn('MISMATCH',(p/'diff.csv').read_text())
    def test_duplicate_rows_fail(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);rows=self.rows();self.write(p/'actual.csv',rows+[rows[0]])
            with self.assertRaisesRegex(ValueError,'Duplicate'):compat.compare(ROOT,p/'actual.csv',p/'diff.csv')

if __name__=='__main__':unittest.main()
