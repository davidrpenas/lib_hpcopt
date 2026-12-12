from derivcheck.runner import run_provider, REGISTRY
from derivcheck.report import write_report

def test_report_written_and_gate_true(tmp_path):
    results = [run_provider(REGISTRY["sphere5"](), n_random=3),
               run_provider(REGISTRY["linlsq_8x4"](), n_random=3)]
    md = tmp_path/"VALIDATION_REPORT.md"; h5 = tmp_path/"deriv.h5"
    ok = write_report(results, str(md), str(h5))
    assert ok is True
    assert md.exists() and h5.exists()
    text = md.read_text()
    assert "sphere5" in text and "PASS" in text
