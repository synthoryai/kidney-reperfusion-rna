import unittest
from io import StringIO

import numpy as np

import study


class ReperfusionTests(unittest.TestCase):
    def test_tied_rank_trimming(self):
        # A tied rank of 2.5 falls below a lower bound of 3.
        a = np.array([0, 1, 1, 2, 3, 4, 5, 6, 7, 8])
        np.testing.assert_array_equal(study.trimmed(a, .2),
                                      [False]*3 + [True]*5 + [False]*2)

    def test_scaled_prior_and_library_sizes(self):
        counts = np.array([[0., 0.], [1., 2.], [3., 6.]])
        log_cpm, cpm, factors = study.normalize(counts, [0, 1])
        np.testing.assert_allclose(factors, [1, 1])
        np.testing.assert_allclose(cpm, [[0, 0], [250000, 250000]])
        np.testing.assert_allclose(log_cpm[0], np.log2(1e6/8))
        np.testing.assert_allclose(log_cpm[:, 0], log_cpm[:, 1])

    def test_bad_library_fails(self):
        with self.assertRaises(ValueError):
            study.normalize(np.array([[1., 0.], [3., 0.]]), [1])

    def test_metadata_must_match_header(self):
        stream = StringIO('!Sample_geo_accession\t"GSM1"\t"GSM2"\n'
                          '!series_matrix_table_begin\n"ID_REF"\t"GSM2"\t"GSM1"\n')
        with self.assertRaises(ValueError):
            study.metadata(stream, 2)

    def test_concordance_no_imputation(self):
        selected, y = study.concordant_labels(["1", "1", "0", None, "1", "0", "0", "0"])
        self.assertEqual(selected, [0, 3])
        np.testing.assert_array_equal(y, [1, 0])

    def test_firth_separation(self):
        # With a binary indicator, the two fitted odds equal the half-cell corrected odds.
        x = np.column_stack([np.ones(8), np.repeat([0, 1], 4)])
        y = x[:, 1].copy()
        model = study.profile(x, y)
        self.assertAlmostEqual(model["odds_ratio"], 81, places=7)

    def test_profile_symmetric_data(self):
        x = np.column_stack([np.ones(40), np.repeat([0, 1], 20)])
        y = np.tile([0, 1], 20)
        result = study.profile(x, y)
        self.assertAlmostEqual(result["lower_95"] * result["upper_95"], 1, places=8)

    def test_clinical_threshold(self):
        self.assertEqual(study.clinical_decision({"lower_95": .3, "upper_95": 2/3}), "supported")
        self.assertEqual(study.clinical_decision({"lower_95": 2/3, "upper_95": .9}), "inconclusive")
        self.assertEqual(study.clinical_decision({"lower_95": .7, "upper_95": .9}), "weakened")

    def test_molecular_conjunction(self):
        positive = {"positive_control": {"lower_95": 1}, "difference": {"lower_95": .6, "upper_95": 1},
                    "feedback": {"mean": 1}}
        uncertain = dict(positive, difference={"lower_95": .5, "upper_95": .8})
        self.assertEqual(study.molecular_verdict([positive, positive]), "supported")
        self.assertEqual(study.molecular_verdict([positive, uncertain]), "inconclusive")
