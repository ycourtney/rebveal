"""The reference block mixes file paths with sidecar metadata.

`_reference_block` reads the pickle sidecar and returns `build`, `contigs`,
`gtf_md5`, `libraries` and `panel_*_missing` alongside the two real file paths
(`gtf`, `lowcomplexity_bed`). Provenance used to fingerprint every value, so
`os.stat()` was handed a LIST and raised TypeError.

That fired at the end of `build_provenance` -- after counting, calling and
composition had all succeeded -- so a 28-minute run on a capture library was
discarded while writing its own receipt. These tests pin both the specific
shape that crashed and the general rule.
"""
from __future__ import annotations

import rebveal._call_internal as ci


def test_list_valued_reference_entry_does_not_raise():
    """The exact shape that killed the run: `contigs` is a list."""
    block = {
        "source": "sidecar",
        "build": "rescue",
        "gtf": "/nonexistent/ebv_rescue.gtf",
        "gtf_md5": "d41d8cd98f00b204e9800998ecf8427e",
        "contigs": ["V01555.2", "EBV_DEL", "V01555_TRJUNC"],
        "lowcomplexity_bed": "/nonexistent/ebv_lowcomplexity_all.bed",
        "panel_latency_missing": [],
        "panel_lytic_missing": ["BALF3"],
        "libraries": ["sampleC2_hyb"],
    }
    out = ci.fingerprint_reference_block(block)

    # Metadata survives verbatim -- that is the point of the block.
    assert out["contigs"] == ["V01555.2", "EBV_DEL", "V01555_TRJUNC"]
    assert out["build"] == "rescue"
    assert out["libraries"] == ["sampleC2_hyb"]
    assert out["panel_lytic_missing"] == ["BALF3"]
    assert out["gtf_md5"] == "d41d8cd98f00b204e9800998ecf8427e"


def test_file_keys_are_still_fingerprinted(tmp_path):
    """The fix must not stop fingerprinting the files it exists to fingerprint."""
    gtf = tmp_path / "ebv_rescue.gtf"
    gtf.write_text('chr1\ttest\texon\t1\t100\t.\t+\t.\tgene_name "BART";\n')
    out = ci.fingerprint_reference_block({"gtf": str(gtf), "build": "rescue"})

    assert isinstance(out["gtf"], dict), "gtf must still be a fingerprint record"
    assert out["gtf"]["md5"], "a readable file must carry a digest"
    assert out["gtf"]["size_bytes"] == gtf.stat().st_size
    # A non-file key is passed through, NOT stat()ed into an 'unreadable' status.
    assert out["build"] == "rescue"


def test_missing_reference_file_is_reported_not_raised():
    out = ci.fingerprint_reference_block({"gtf": "/nonexistent/nope.gtf"})
    assert "unreadable" in out["gtf"]["status"]


def test_build_provenance_survives_a_sidecar_shaped_reference():
    """End to end through the function that actually crashed."""
    prov = ci.build_provenance(
        resolved_config={},
        seed=0,
        inputs={},
        reference={"build": "rescue",
                   "contigs": ["V01555.2", "EBV_DEL"],
                   "gtf": "/nonexistent/ebv_rescue.gtf"},
    )
    assert prov["reference"]["contigs"] == ["V01555.2", "EBV_DEL"]
    assert prov["rebveal_version"]


def test_file_fingerprint_never_raises_on_a_bad_type():
    """Defence in depth: nothing handed to this may discard a finished run."""
    for bad in ([1, 2, 3], {"a": 1}, {1, 2}, object()):
        rec = ci.file_fingerprint(bad)
        assert rec["status"].startswith("not_a_path:"), bad
        assert "value" in rec


def test_none_and_empty_still_report_not_configured():
    assert ci.file_fingerprint(None)["status"] == "not_configured"
    assert ci.file_fingerprint("")["status"] == "not_configured"
