from pathlib import Path
from gardenia.environment.verification import reference_series,partition_series,verify_baseline
ROOT=Path(__file__).resolve().parents[1]


def test_a2_12_13_all_legacy_pairs(tmp_path):
    result=reference_series(ROOT,tmp_path/'series')
    assert result['pairs']==60 and result['completed']==120
    assert result['passed'],result
    assert abs(result['primary_rms_ratio_pct']-.9252)<.002


def test_a2_14_partition_and_fine(tmp_path):
    result=partition_series(ROOT,tmp_path/'partition')
    assert result['passed'],result


def test_a2_17_frozen_baseline():
    assert verify_baseline(ROOT)['source_sha']=='e6ca61805fa89b98ec0bdf68644374bc42e8c9f2'
