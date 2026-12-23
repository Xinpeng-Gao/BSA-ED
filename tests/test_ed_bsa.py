"""Run with python -m unittest discover -s tests -v from the repository root."""
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET

import ed_bsa as ed

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "examples" / "example.vcf"


def rows(file):
    with ed.open_text(file) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


class AnalysisTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def cli(self, *args, code=0):
        p = subprocess.run([sys.executable, "-X", "utf8", str(ROOT / "ed_bsa.py"), *args],
                           cwd=self.folder, capture_output=True, encoding="utf-8")
        self.assertEqual(p.returncode, code, p.stdout + p.stderr)
        return p.stdout + p.stderr

    def fixture(self, positions, *, extra=False):
        header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tL\tH"
        body = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100>",
                header + ("\tP" if extra else "")]
        for i, p in enumerate(positions):
            high = "3,7" if i % 2 == 0 else "7,3"
            body.append(f"chr1\t{p}\t.\tA\tG\t100\tPASS\tQD=8;MQ=60;DP=20;FS=0;ReadPosRankSum=0"
                        f"\tGT:AD:GQ\t0|1:8,2:50\t0/1:{high}:50" + ("\t0/0:10,0:99" if extra else ""))
        vcf = self.folder / "test.vcf"
        vcf.write_text("\n".join(body)+"\n", encoding="ascii")
        return vcf

    def test_default_demo(self):
        self.cli(DEMO)
        out = self.folder / "ED_result"
        report = json.loads((out / "run.json").read_text())
        self.assertEqual(report["counts"]["kept"], 478)
        self.assertEqual(report["parameters"]["power"], 4)
        self.assertEqual(len(rows(out / "windows.tsv")), 202)
        peaks = [r for r in rows(out / "intervals.tsv") if r["level"] == "P99"]
        self.assertEqual(len(peaks), 2)
        self.assertEqual((peaks[0]["chrom"], peaks[0]["peak_center"]), ("chr2", "2850000"))
        self.assertAlmostEqual(float(peaks[0]["peak_ED4"]), .987285)
        self.assertIn("already exists", self.cli(DEMO, code=1))

    def test_powers_before_averaging(self):
        vcf = self.fixture([1, 50, 51, 100])
        for power, name, title in [(1,"ED","ED"), (2,"ED2","ED²"), (4,"ED4","ED⁴"), (5,"ED5","ED⁵")]:
            with self.subTest(power=power):
                self.cli(vcf, "--window", "100", "--step", "50", "--min-snps", "4",
                         "--power", str(power), "-o", name)
                folder = self.folder / name
                site = rows(folder / "sites.tsv.gz")[0]
                win = rows(folder / "windows.tsv")[0]
                self.assertEqual(win["max_gap"], "49")
                self.assertEqual(win["markers"], "4")
                self.assertEqual(win["above_P95"], "0")
                self.assertAlmostEqual(float(site[name]), (math.sqrt(.5))**power)
                expected = (math.sqrt(.5)**power + math.sqrt(.02)**power) / 2
                self.assertAlmostEqual(float(win[name+"_mean"]), expected)
                svg = ET.parse(folder / (name+".svg"))
                self.assertIn("Window mean "+title, "".join(svg.getroot().itertext()))
        self.cli(vcf, "--power", "3", code=2)

    def test_compressed_input_and_reversed_bulks(self):
        packed = self.folder / "example.vcf.gz"
        packed.write_bytes(gzip.compress(DEMO.read_bytes()))
        self.assertEqual(self.cli(packed, "--list-samples").split(), ["Low", "High"])
        self.cli(DEMO, "-o", "plain")
        self.cli(packed, "--b0", "High", "--b1", "Low", "-o", "reverse", "--no-sites")
        a, b = self.folder / "plain", self.folder / "reverse"
        self.assertFalse((b / "sites.tsv.gz").exists())
        self.assertEqual(rows(a / "intervals.tsv"), rows(b / "intervals.tsv"))
        for x,y in zip(rows(a / "windows.tsv"), rows(b / "windows.tsv")):
            self.assertEqual(x["ED4_mean"], y["ED4_mean"])
            self.assertAlmostEqual(float(x["delta_mean"]), -float(y["delta_mean"]))

    def test_cluster_and_filtered_mode(self):
        vcf = self.fixture([1, 2, 4, 30, 31, 34, 90], extra=True)
        self.cli(vcf, code=1)
        for mode, count in [([], 4), (["--filtered"], 7)]:
            out = str(count)
            self.cli(vcf, "--b0", "L", "--b1", "H", "-o", out, *mode, code=2)
            report = json.loads((self.folder / out / "run.json").read_text())
            self.assertEqual(report["counts"]["kept"], count)
            self.assertEqual(report["status"], "no_eligible_windows")

    def test_fails_on_bad_order_or_duplicates(self):
        for key, positions in [("unsorted", [20,10]), ("Duplicate", [20,20])]:
            self.assertIn(key,self.cli(self.fixture(positions), "-o", key, code=1))

    def test_missing_genotype_and_bad_depth(self):
        vcf = self.fixture([1,50,100])
        text = vcf.read_text().replace("0|1:8,2:50","./.:8,2:50",1).replace("0/1:7,3:50","0/1:.:50")
        vcf.write_text(text,encoding="ascii")
        self.cli(vcf, code=2)
        qc = json.loads((self.folder/"ED_result"/"run.json").read_text())["counts"]
        self.assertEqual((qc["bad_gt"],qc["bad_ad"],qc["kept"]), (1,1,1))

    def test_interval_breaks_and_strict_cutoff(self):
        wins = [ed.Window(c,s,s+99,s+49,25,10,ok,0,0,v)
                for c,s,ok,v in [("a",1,1,.9),("a",11,1,.8),("a",21,1,.5),
                                 ("a",31,1,.7),("a",41,0,None),("a",51,1,.6),("b",1,1,.55)]]
        self.assertEqual([len(b) for b in ed.intervals(wins,.5,10)], [2,1,1,1])
        self.assertAlmostEqual(ed.quantile([0,1,2,3],.95),2.85)


if __name__ == "__main__":
    unittest.main()
