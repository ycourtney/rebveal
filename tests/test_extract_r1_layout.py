"""Extract must work at any R1 length, on 5' or 3' chemistry.

R1 mining assumes the 10x 5' layout: CB, UMI, TSO, then cDNA. A 10x 3' R1 is
CB, UMI, then a 30 nt poly(dT) primer. Sequenced at 28 bp the two are
indistinguishable and there is nothing to mine. Sequenced long, a 3' R1 used
to have its poly(dT) tail emitted as a second "cDNA" record under the same
barcode, antisense to R2.
"""
from __future__ import annotations

import gzip
import random
from pathlib import Path

from click.testing import CliRunner

from rebveal import cli
from rebveal._extract import TSO_SEQ, detect_r1_layout, extract_reads

R2_SEQ = "ACGTACGTAC" * 9
TAIL = "GATTACAGGC" * 8  # what follows the constant region on a long R1


def _reads(n: int, umi_len: int, after_umi: str, seed: int = 7) -> list[str]:
    rng = random.Random(seed)
    return ["".join(rng.choice("ACGT") for _ in range(16 + umi_len)) + after_umi
            for _ in range(n)]


def _write(path: Path, seqs: list[str]) -> str:
    with gzip.open(path, "wt") as f:
        for i, seq in enumerate(seqs):
            f.write(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return str(path)


def _pair(tmp_path: Path, r1_seqs: list[str]) -> tuple[str, str]:
    r1 = _write(tmp_path / "R1.fq.gz", r1_seqs)
    r2 = _write(tmp_path / "R2.fq.gz", [R2_SEQ] * len(r1_seqs))
    return r1, r2


def _names(path: Path) -> list[str]:
    with gzip.open(path, "rt") as f:
        return [line[1:].strip() for i, line in enumerate(f) if i % 4 == 0]


# --- layout detection ------------------------------------------------------ #

def test_long_five_prime_v3_r1_is_recognised(tmp_path):
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 12, TSO_SEQ + TAIL))
    layout = detect_r1_layout(r1)
    assert (layout.kind, layout.umi_len) == ("five_prime", 12)


def test_long_five_prime_v2_r1_is_recognised(tmp_path):
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 10, TSO_SEQ + TAIL))
    layout = detect_r1_layout(r1)
    assert (layout.kind, layout.umi_len) == ("five_prime", 10)


def test_long_three_prime_v3_r1_is_recognised(tmp_path):
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 12, "T" * 30 + TAIL))
    layout = detect_r1_layout(r1)
    assert (layout.kind, layout.umi_len) == ("three_prime", 12)


def test_long_three_prime_v2_r1_is_recognised(tmp_path):
    """3' v2 has a 10 nt UMI, so poly(dT) starts 2 nt earlier than in v3."""
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 10, "T" * 30 + TAIL))
    layout = detect_r1_layout(r1)
    assert (layout.kind, layout.umi_len) == ("three_prime", 10)


def test_barcode_only_r1_carries_no_chemistry_signal(tmp_path):
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 12, ""))
    layout = detect_r1_layout(r1)
    assert layout.kind == "barcode_only"
    assert layout.umi_len is None


def test_long_r1_with_neither_signature_is_unknown(tmp_path):
    r1 = _write(tmp_path / "r1.fq.gz", _reads(200, 12, "GACGACGACGACG" + TAIL))
    assert detect_r1_layout(r1).kind == "unknown"


# --- extraction ------------------------------------------------------------ #

def test_extract_reads_can_leave_r1_unmined(tmp_path):
    r1, r2 = _pair(tmp_path, _reads(5, 12, "T" * 30 + TAIL))
    bc, cdna = tmp_path / "bc.fq.gz", tmp_path / "cdna.fq.gz"
    stats = extract_reads(r1, r2, bc, cdna, mine_r1=False)
    assert stats["n_r1_cdna_recovered"] == 0
    assert _names(cdna) == [f"r{i}/r2" for i in range(5)]
    assert _names(bc) == _names(cdna), "barcode and cDNA files must stay 1:1"


def _cli_extract(tmp_path: Path, r1_seqs: list[str], *extra: str):
    r1, r2 = _pair(tmp_path, r1_seqs)
    out = tmp_path / "out"
    result = CliRunner().invoke(cli.main, [
        "extract", "S1", "--r1", r1, "--r2", r2, "--out-dir", str(out), *extra])
    assert result.exit_code == 0, result.output
    return result, out


def test_cli_does_not_mine_poly_dt_from_a_long_three_prime_r1(tmp_path):
    result, out = _cli_extract(tmp_path, _reads(50, 12, "T" * 30 + TAIL))
    names = _names(out / "S1_cdna.fq.gz")
    assert len(names) == 50 and not any(n.endswith("/r1cdna") for n in names)
    assert "3'" in result.output, "the skip must be announced, not silent"


def test_cli_still_mines_a_long_five_prime_r1(tmp_path):
    _result, out = _cli_extract(tmp_path, _reads(50, 12, TSO_SEQ + TAIL))
    names = _names(out / "S1_cdna.fq.gz")
    assert sum(n.endswith("/r1cdna") for n in names) == 50


def test_cli_handles_a_barcode_only_r1(tmp_path):
    _result, out = _cli_extract(tmp_path, _reads(50, 12, ""))
    assert len(_names(out / "S1_cdna.fq.gz")) == 50


def test_cli_takes_the_three_prime_v2_umi_length_from_the_reads(tmp_path):
    """Unset --umi-len on 3' v2: a 28 nt barcode would swallow 2 poly(dT) Ts."""
    _result, out = _cli_extract(tmp_path, _reads(50, 10, "T" * 30 + TAIL))
    with gzip.open(out / "S1_R1.fq.gz", "rt") as f:
        f.readline()
        assert len(f.readline().strip()) == 26


def test_cli_r1_cdna_on_overrides_detection(tmp_path):
    _result, out = _cli_extract(tmp_path, _reads(50, 12, "T" * 30 + TAIL),
                                "--r1-cdna", "on")
    assert sum(n.endswith("/r1cdna") for n in _names(out / "S1_cdna.fq.gz")) == 50


def test_cli_r1_cdna_off_overrides_detection(tmp_path):
    _result, out = _cli_extract(tmp_path, _reads(50, 12, TSO_SEQ + TAIL),
                                "--r1-cdna", "off")
    assert not any(n.endswith("/r1cdna") for n in _names(out / "S1_cdna.fq.gz"))
