import contextlib
import io
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from fasta_qc import read_fasta, summarize, main as qc_main
from alignment_stats import site_counts, distances, main as stats_main


class SequenceToolsTests(unittest.TestCase):
    def test_fasta_multiline_and_case(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "input.fa"
            path.write_text(">a description\nacg\nTN-\n>b\nGG\n")
            self.assertEqual(read_fasta(path), [("a", "ACGTN-"), ("b", "GG")])

    def test_rejects_malformed_fasta(self):
        for invalid in ["ACGT\n", ">a\n", ">a\nAX\n", ">a\nAC\n>a\nGT\n"]:
            with self.subTest(invalid=invalid), tempfile.TemporaryDirectory() as temp:
                path = Path(temp) / "input.fa"
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    read_fasta(path)

    def test_gc_and_missing(self):
        self.assertEqual(summarize("a", "ACGTN-"), ("a", 6, 5, 4, 1, 1, 50.0))
        self.assertEqual(summarize("b", "NN--")[-1], "NA")

    def test_site_statistics(self):
        result = site_counts([("a", "AC-N"), ("b", "ACGN"),
                              ("c", "ATGN"), ("d", "AT-N")])
        self.assertEqual(result, {"invariant": 2, "variable": 1,
                                  "parsimony_informative": 1,
                                  "uninformative_missing": 1})

    def test_pairwise_deletion(self):
        self.assertEqual(list(distances([("a", "AC-N"), ("b", "ATGN")])),
                         [("a", "b", 2, 1, 0.5)])
        self.assertEqual(list(distances([("a", "NN"), ("b", "--")]))[0][-1], "NA")

    def test_invalid_alignment(self):
        with self.assertRaises(ValueError):
            site_counts([("a", "A"), ("b", "AC")])
        with self.assertRaises(ValueError):
            site_counts([("a", "A")])

    def test_example_cli(self):
        path = Path(__file__).resolve().parents[1] / "examples" / "synthetic_alignment.fasta"
        for command, args, header in [(qc_main, [str(path)], "id,alignment_length"),
                                       (stats_main, [str(path)], "metric,value"),
                                       (stats_main, [str(path), "--mode", "pairs"], "id_a,id_b")]:
            with self.subTest(args=args), contextlib.redirect_stdout(io.StringIO()) as out:
                command(args)
                self.assertTrue(out.getvalue().startswith(header))


if __name__ == "__main__":
    unittest.main()
