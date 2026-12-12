from derivcheck.runner import run_provider, REGISTRY

def test_run_provider_all_pass_on_reference():
    prov = REGISTRY["linlsq_8x4"]()
    out = run_provider(prov, n_random=4, seed=0)
    assert out["all_passed"] is True
    assert out["provider"] == "linlsq_8x4"
    assert "git_sha" in out and len(out["records"]) > 0
    # every record carries its point label
    assert all("point" in r for r in out["records"])
