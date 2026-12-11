import os
import sys
import tempfile
import unittest

from mfsflow.scripts.run_featurecounts import _best_intron_assignment, load_saf_interval_index, parse_gtf_and_create_saf


class SafBuilderTests(unittest.TestCase):
    def test_same_gene_keeps_exons_and_introns_on_each_chromosome(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gtf = os.path.join(tmpdir, "genes.gtf")
            with open(gtf, "w") as handle:
                for chrom, start, end in (
                    ("chr1", 100, 120), ("chr2", 150, 170),
                    ("chr1", 200, 220), ("chr2", 300, 330),
                ):
                    handle.write(f'{chrom}\tT\texon\t{start}\t{end}\t.\t+\t.\tgene_id "G1";\n')

            saf, names = parse_gtf_and_create_saf(gtf, os.path.join(tmpdir, "sample"))
            self.assertEqual(names, {"G1": "G1"})
            with open(saf) as handle:
                rows = set(handle.read().splitlines()[1:])
            self.assertEqual(rows, {
                "G1\tchr1\t100\t120\t+", "G1\tchr1\t200\t220\t+",
                "G1\tchr2\t150\t170\t+", "G1\tchr2\t300\t330\t+",
                "G1__INTRON__\tchr1\t121\t199\t+",
                "G1__INTRON__\tchr2\t171\t299\t+",
            })

    def test_introns_are_clipped_away_from_overlapping_gene_bodies(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gtf = os.path.join(tmpdir, "genes.gtf")
            with open(gtf, "w") as f:
                f.write('chr1\tT\texon\t100\t120\t.\t+\t.\tgene_id "geneA"; gene_name "A";\n')
                f.write('chr1\tT\texon\t200\t220\t.\t+\t.\tgene_id "geneA"; gene_name "A";\n')
                f.write('chr1\tT\texon\t150\t160\t.\t+\t.\tgene_id "geneB"; gene_name "B";\n')
                f.write('chr1\tT\texon\t400\t420\t.\t+\t.\tgene_id "geneB"; gene_name "B";\n')

            saf, gene_map = parse_gtf_and_create_saf(gtf, os.path.join(tmpdir, "sample"))
            self.assertEqual(gene_map["geneA"], "A")
            self.assertTrue(os.path.exists(os.path.join(tmpdir, "sample.exon.saf")))
            self.assertTrue(os.path.exists(os.path.join(tmpdir, "sample.intron.saf")))

            with open(saf) as f:
                lines = [line.strip().split("\t") for line in f if not line.startswith("GeneID")]

            introns = [row for row in lines if row[0] == "geneA__INTRON__"]
            self.assertEqual(
                introns,
                [
                    ["geneA__INTRON__", "chr1", "121", "149", "+"],
                ],
            )

            self.assertNotIn(["geneA__INTRON__", "chr1", "150", "160", "+"], introns)
            self.assertNotIn(["geneA__INTRON__", "chr1", "161", "199", "+"], introns)

    def test_introns_respect_r_length_limits(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gtf = os.path.join(tmpdir, "genes.gtf")
            with open(gtf, "w") as f:
                f.write('chr1\tT\texon\t100\t120\t.\t+\t.\tgene_id "short"; gene_name "short";\n')
                f.write('chr1\tT\texon\t126\t140\t.\t+\t.\tgene_id "short"; gene_name "short";\n')
                f.write('chr1\tT\texon\t1000\t1020\t.\t+\t.\tgene_id "long"; gene_name "long";\n')
                f.write('chr1\tT\texon\t101050\t101070\t.\t+\t.\tgene_id "long"; gene_name "long";\n')

            saf, _gene_map = parse_gtf_and_create_saf(gtf, os.path.join(tmpdir, "sample"))
            with open(saf) as f:
                content = f.read()

            self.assertNotIn("short__INTRON__", content)
            self.assertNotIn("long__INTRON__", content)

    def test_hybrid_intron_assignment_uses_intron_saf(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            saf = os.path.join(tmpdir, "introns.saf")
            with open(saf, "w") as f:
                f.write("GeneID\tChr\tStart\tEnd\tStrand\n")
                f.write("geneA__INTRON__\tchr1\t121\t149\t+\n")
                f.write("geneB__INTRON__\tchr1\t200\t230\t-\n")

            index, starts = load_saf_interval_index(saf)

            gene, category = _best_intron_assignment("chr1", [(124, 130)], 0, False, index, starts)
            self.assertEqual((gene, category), ("geneA", "Intron"))

            gene, category = _best_intron_assignment("chr1", [(124, 130)], 1, True, index, starts)
            self.assertEqual((gene, category), (None, "Intergenic"))

            # Multi-block read and tie-breaking -> Ambiguity
            with tempfile.TemporaryDirectory() as tmpdir2:
                saf2 = os.path.join(tmpdir2, "tie.saf")
                with open(saf2, "w") as f:
                    f.write("GeneID\tChr\tStart\tEnd\tStrand\n")
                    f.write("geneA__INTRON__\tchr1\t100\t150\t+\n")
                    f.write("geneB__INTRON__\tchr1\t100\t150\t+\n")
                index2, starts2 = load_saf_interval_index(saf2)
                self.assertEqual(
                    _best_intron_assignment("chr1", [(109, 120), (129, 140)], 1, False, index2, starts2),
                    (None, "Ambiguity"),
                )

            # Duplicate intron tuple in same bin must not double-count overlap
            dup_index = {
                ("chr1", "+", 0): [(100, 150, "geneA"), (100, 150, "geneA"), (100, 130, "geneB")]
            }
            self.assertEqual(
                _best_intron_assignment("chr1", [(100, 140)], 1, False, dup_index, {}),
                ("geneA", "Intron"),
            )

    def test_exon_extension_with_bisect_respects_buffer_and_neighbors(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            gtf = os.path.join(tmpdir, "genes.gtf")
            with open(gtf, "w") as f:
                f.write('chr1\tT\texon\t100\t200\t.\t+\t.\tgene_id "genePlus"; gene_name "P";\n')
                f.write('chr1\tT\texon\t250\t300\t.\t+\t.\tgene_id "geneNext"; gene_name "N";\n')
                f.write('chr1\tT\texon\t500\t600\t.\t-\t.\tgene_id "geneMinus"; gene_name "M";\n')
                f.write('chr1\tT\texon\t100\t450\t.\t-\t.\tgene_id "genePrev"; gene_name "R";\n')

            saf, _ = parse_gtf_and_create_saf(
                gtf,
                os.path.join(tmpdir, "ext"),
                exon_extension=True,
                extension_length=100,
                buffer_length=20,
            )
            with open(saf) as f:
                rows = [line.strip().split("\t") for line in f if not line.startswith("GeneID")]
            exons = {row[0]: (int(row[2]), int(row[3])) for row in rows if "__INTRON__" not in row[0]}
            # genePlus: dist = 250 - 200 = 50 -> ext = 50 - 20 = 30 -> (100, 230)
            self.assertEqual(exons["genePlus"], (100, 230))
            # geneMinus: dist = 500 - 450 = 50 -> ext = 50 - 20 = 30 -> (470, 600)
            self.assertEqual(exons["geneMinus"], (470, 600))


if __name__ == "__main__":
    unittest.main()
