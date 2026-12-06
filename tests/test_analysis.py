import unittest
import numpy as np
from app import demo, process, lag_scan, parameter_sweep

class AnalysisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.t, cls.h, cls.l, cls.fs = demo(42)
        cls.wh, cls.f, cls.p = process(cls.t, cls.h, cls.fs)
        cls.wl, _, _ = process(cls.t, cls.l, cls.fs)

    def test_injected_delay_and_polarity(self):
        lag, r = lag_scan(self.t, self.wh, self.wl, self.fs)
        i = np.argmax(np.abs(r))
        self.assertLess(abs(lag[i] - 7), 1)
        self.assertLess(r[i], 0)
        self.assertTrue(np.all(np.abs(r) <= 1))

    def test_psd(self):
        self.assertTrue(np.all(np.isfinite(self.wh)))
        self.assertTrue(np.all(self.p >= 0))
        self.assertTrue(np.all(np.diff(self.f) > 0))

    def test_bad_inputs(self):
        with self.assertRaises(ValueError):
            process(self.t, self.h, self.fs, 400, 100)
        with self.assertRaises(ValueError):
            process(self.t, self.h[:-1], self.fs)
        with self.assertRaises(ValueError):
            process(self.t, np.zeros_like(self.h), self.fs)
        with self.assertRaises(ValueError):
            lag_scan(self.t, self.wh, self.wl[:-1], self.fs)
        with self.assertRaises(ValueError):
            lag_scan(self.t, self.wh, self.wl, self.fs, width=-1)

    def test_sweep(self):
        rows = parameter_sweep(self.t, self.h, self.l, self.fs)
        self.assertEqual(len(rows), 9)
        self.assertEqual(len({(r["low_hz"],r["high_hz"],r["window_s"]) for r in rows}),9)
        for row in rows:
            self.assertLessEqual(abs(row["lag_ms"]), 10)
            self.assertLessEqual(abs(row["pearson_r"]), 1)
            self.assertTrue(np.isfinite(row["control_max_abs_r"]))

if __name__ == "__main__":
    unittest.main()
