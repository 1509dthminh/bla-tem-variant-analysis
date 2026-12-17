import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "video"))

from protein_align import global_align, load_blosum62  # noqa: E402


def _read_csv(filename: str) -> list[dict[str, str]]:
    with (ROOT / "results" / filename).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def _read_proteins() -> dict[str, str]:
    prots: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []
    for raw in (ROOT / "results" / "proteins.fasta").read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                prots[name] = "".join(chunks)
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        prots[name] = "".join(chunks)
    return prots


def test_tem3_data_facts_match_script():
    """Verify every TEM-3 number shown in the video matches real results/ and data/."""
    dna_muts = [r for r in _read_csv("mutations_dna.csv") if r["variant"] == "TEM-3"]
    assert len(dna_muts) == 8
    assert all(r["type"] == "substitution" for r in dna_muts)

    prot_muts = [r for r in _read_csv("mutations_protein.csv") if r["variant"] == "TEM-3"]
    assert sum(1 for r in prot_muts if r["type"] == "synonymous") == 5
    missense = [r for r in prot_muts if r["type"] == "missense"]
    assert len(missense) == 3

    impacts = [
        r for r in _read_csv("protein_impact.csv") if r["variant"] == "TEM-3" and r["type"] == "missense"
    ]
    assert [(r["label"], int(r["blosum62"])) for r in impacts] == [
        ("Q39K", 1),
        ("E104K", 1),
        ("G238S", 0),
    ]

    cmp_row = next(r for r in _read_csv("protein_compare.csv") if r["variant"] == "TEM-3")
    assert int(cmp_row["score"]) == 1454
    assert int(cmp_row["matches"]) == 283
    assert int(cmp_row["mismatches"]) == 3
    assert int(cmp_row["n_missense"]) == 3
    assert cmp_row["check"] == "True"
    assert round(float(cmp_row["identity"]) * 100, 2) == 98.95
    assert round(float(cmp_row["similarity"]) * 100, 2) == 99.65

    blosum = load_blosum62(ROOT / "data" / "blosum62.txt")
    prots = _read_proteins()
    sub1 = prots["TEM-1"][99:103]  # 1-based positions 100..103
    sub3 = prots["TEM-3"][99:103]
    assert (sub1, sub3) == ("LVEY", "LVKY")
    slice_score, _, _ = global_align(sub1, sub3, blosum, gap=-4)
    assert slice_score == 16


def test_voiceover_segments_and_manifest():
    """Verify voiceover segments and generated manifest cover ~2 minutes."""
    import generate_voiceover

    assert len(generate_voiceover.SEGMENTS) == 6
    manifest_path = ROOT / "video" / "audio" / "manifest.json"
    assert manifest_path.exists(), f"Missing {manifest_path}"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert len(manifest["segments"]) == 6
    for seg in manifest["segments"]:
        audio_file = ROOT / "video" / "audio" / f"{seg['id']}.mp3"
        assert audio_file.exists(), f"Missing audio {audio_file}"
        assert seg["duration"] > 5.0
    assert 105.0 <= manifest["total_duration"] <= 135.0


def test_rendered_video_streams_and_duration():
    """Verify final MP4 exists with 1920x1080, 60fps, video+audio streams, ~2 min."""
    mp4_path = ROOT / "video" / "output" / "blatem_algorithm_overview.mp4"
    assert mp4_path.exists(), f"Missing rendered video {mp4_path}"

    probe = subprocess.run(
        [
            "ffprobe",
            "-v",
            "error",
            "-show_entries",
            "stream=codec_type,codec_name,width,height,r_frame_rate:format=duration",
            "-of",
            "json",
            str(mp4_path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    info = json.loads(probe.stdout)
    streams = {s["codec_type"]: s for s in info["streams"]}
    assert "video" in streams and "audio" in streams
    assert streams["video"]["width"] == 1920
    assert streams["video"]["height"] == 1080
    num, den = (int(x) for x in streams["video"]["r_frame_rate"].split("/"))
    assert num / den == pytest.approx(60.0, abs=0.1)
    duration = float(info["format"]["duration"])
    assert 105.0 <= duration <= 135.0
