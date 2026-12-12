import pandas as pd

from oktopy.contrasts import _condition


def test_numeric_range_on_any_column():
    m = pd.DataFrame({"age": ["0.2", "0.5", "1.1", "nan"], "disease": ["a"] * 4})
    f = _condition("age", {"min": 0.5}, "x.case", {"name": "lewy_stage"})
    assert f(m).tolist() == [False, True, True, False]
    g = _condition("age", {"max": 0.49}, "x.case", {"name": "lewy_stage"})
    assert g(m).tolist() == [True, False, False, False]
    # a column the units lack matches nothing
    h = _condition("weeks", {"min": 1}, "x.case", {"name": "lewy_stage"})
    assert not h(m).any()
