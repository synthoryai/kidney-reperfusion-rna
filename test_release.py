import json
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
import hashlib
import contextlib
from io import StringIO
from unittest.mock import patch
import reproduce as cli
from build_page import export, load
from compare_results import fields


class CheckRelease(unittest.TestCase):
    def setUp(self):
        self.meta=load("article.json")
        self.expected=load("expected.json")

    def test_expected_is_a_complete_comparison(self):
        self.assertGreater(cli.compare(self.expected, self.expected, self.meta), 0)
        with self.assertRaises(ValueError):
            cli.compare(self.expected, {}, self.meta)

    def test_false_matches(self):
        for v in [True, 1.0, "1", 2]:
            with self.assertRaises(ValueError):
                cli.compare({"count":1}, {"count":v}, self.meta)
        with self.assertRaises(ValueError):
            cli.compare([1.,2.], [2.,1.], self.meta)
        with self.assertRaises(ValueError):
            cli.compare({"positive":False}, {"positive":True}, self.meta)

    def test_invalid_json(self):
        with self.assertRaises(ValueError):
            json.loads('{"n":1,"n":2}',object_pairs_hook=fields)
        with self.assertRaises(ValueError):
            cli.strict([float('nan')])

    def test_corrupted_cache(self):
        with TemporaryDirectory() as temp:
            sample=Path(temp)/"data"
            sample.write_bytes(b'AB')
            spec=dict(bytes=2,sha256=hashlib.sha256(b'AB').hexdigest())
            cli.integrity(sample,spec)
            for b in [b'BA',b'A']:
                sample.write_bytes(b)
                with self.assertRaises(ValueError):
                    cli.integrity(sample,spec)

    def test_manifest(self):
        specs=load("inputs.json")
        self.assertTrue(specs)
        for name,row in specs.items():
            self.assertGreater(row["bytes"],0)
            self.assertRegex(row["sha256"],r"^[0-9a-f]{64}$")
            if row.get("url"):
                self.assertTrue(row["url"].startswith("https://"))
            else:
                cli.integrity(cli.ROOT/"inputs"/name,row)

    def test_fail_closed(self):
        with TemporaryDirectory() as temp, patch.object(cli,"WORK",Path(temp)), \
             contextlib.redirect_stdout(StringIO()) as stream, contextlib.redirect_stderr(StringIO()), \
             patch.object(cli,"acquire",side_effect=ValueError("injected failure")):
            current = Path(temp)/"report"
            current.mkdir()
            (current/"index.html").write_text("stale")
            self.assertEqual(cli.main(),1)
            self.assertFalse(current.exists())
            self.assertNotIn("Computationally reproduced",stream.getvalue())

    def test_article_and_data(self):
        with TemporaryDirectory() as temp:
            target = Path(temp)
            export(self.expected,target)
            self.assertEqual(json.loads((target/"evidence.json").read_text(encoding="utf8")),self.expected)
            page=(target/"index.html").read_text(encoding="utf8")
            self.assertEqual(page.count("data-view="),len(self.meta["figures"]))
            self.assertNotIn("file://",page)
            self.assertEqual(len(set(url for _,url in self.meta["refs"])),len(self.meta["refs"]))
            for i in range(len(self.meta["figures"])):
                self.assertEqual(page.count(f'id="figure{i}"'),1)

    def test_decision_markers(self):
        from build_page import panel
        import re
        def tracks(fig):
            rendered = panel(self.expected, fig, 0)
            return re.findall(r'<div class="track" aria-hidden="true">(.*?)</div>', rendered)

        figure = self.meta['figures'][0]
        rows = tracks(figure)
        counts = [row.count('class="target"') for row in rows]
        self.assertEqual(counts, [1, 1, 0])
        self.assertEqual([row.count('class="target"') for row in tracks(
            dict(figure, rows=list(reversed(figure["rows"]))))], counts[::-1])
        with self.assertRaises(ValueError):
            tracks(dict(figure, threshold_rows=["missing"]))
        from math import log2
        fig = self.meta["figures"][1]
        odds = tracks(fig)
        self.assertEqual([r.count('class="null"') for r in odds], [1, 1])
        self.assertEqual([r.count('class="target"') for r in odds], [1, 0])
        for row in odds:
            self.assertNotIn('class="zero"', row)
        def x(row, name):
            return float(re.search('class="'+name+'" style="left:([.0-9]+)%', row)[1])
        # The release spans 1/4 to 2. Each doubling occupies one third.
        for row, fit in zip(odds, (self.expected["clinical"]["adjusted"],
                                   self.expected["clinical"]["sensitivity"]["unadjusted"])):
            self.assertAlmostEqual(x(row, "null"), 200/3, delta=.00001)
            self.assertAlmostEqual(x(row, "point"), (log2(fit["odds_ratio"])+2)*100/3, delta=.00001)
            self.assertAlmostEqual(x(row, "interval"), (log2(fit["lower_95"])+2)*100/3, delta=.00001)
        self.assertAlmostEqual(x(odds[0], "target"), (log2(2/3)+2)*100/3, delta=.00001)
        self.assertIn('log scale', panel(self.expected, fig, 1))
