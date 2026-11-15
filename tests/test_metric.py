import numpy as np
from probalign import metric
from probalign.evaluate import HIT_DTYPE


def H(rows):
    return np.array([(a, b, 0, 0, s, sc, np.nan) for a, b, s, sc in rows], dtype=HIT_DTYPE)


def test_calibration_and_interpolation():
    rng = np.random.default_rng(0)
    null = {30: rng.normal(20, 2, 5000), 100: rng.normal(25, 2, 5000)}
    Ls, th = metric.calibrate_thresholds(null, 0.01)
    assert abs(th[0] - (20 + 2.326 * 2)) < 0.4 and abs(th[1] - (25 + 2.326 * 2)) < 0.4
    assert (null[30] > th[0]).mean() <= 0.01
    assert metric.threshold_for(30, Ls, th) == th[0] and metric.threshold_for(10, Ls, th) == th[0] and metric.threshold_for(500, Ls, th) == th[1]
    mid = metric.threshold_for(int(np.sqrt(3000)), Ls, th)
    assert th[0] < mid < th[1]


def test_sensitivity_at_fpr_rules():
    Ls, th = np.array([30.0, 100.0]), np.array([10.0, 10.0])
    truth = {"start": np.array([100] * 5), "end": np.array([150] * 5), "strand": np.array([1] * 5)}
    q = [np.zeros(50, dtype=np.uint8)] * 5
    hits = [H([(100, 150, 1, 30), (900, 950, 1, 20)]),  # correct, above threshold
            H([(100, 150, 1, 9)]),                          # correct but below threshold -> 0
            H([(900, 950, 1, 30), (100, 150, 1, 25)]),      # wrong top -> 0 even though truth passes
            H([(900, 950, 1, 30), (100, 150, 1, 30)]),      # tie -> 0.5
            H([])]
    assert metric.sensitivity_at_fpr(hits, q, truth, Ls, th).tolist() == [1.0, 0.0, 0.0, 0.5, 0.0]
    assert metric.false_positive_rate(hits, q, Ls, th) == 0.6
