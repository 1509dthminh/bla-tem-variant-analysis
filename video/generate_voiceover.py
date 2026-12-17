from __future__ import annotations

import asyncio
import json
import subprocess
from pathlib import Path

VOICE = "vi-VN-HoaiMyNeural"
RATE = "+5%"

SEGMENTS: list[dict[str, str]] = [
    {
        "id": "s01_hook",
        "title": "Mở hộp đen End-to-End",
        "text": (
            "Sau các con số thống kê trên slide, hãy cùng mở hộp đen thuật toán: "
            "theo chân biến thể thực tế TEM-3 đi từ tệp dữ liệu thô đầu vào đến kết quả cuối cùng, "
            "và xem điều gì thực sự thay đổi khi chuyển từ gióng hàng DNA sang Protein."
        ),
    },
    {
        "id": "s02_dna_codon",
        "title": "Lướt nửa đầu DNA & Codon",
        "text": (
            "Ở nửa đầu quen thuộc, dữ liệu thô tách làm hai nhánh: "
            "một nhánh quét sáu khung đọc mở, cắt chuẩn vùng CDS thành chuỗi 286 amino acid; "
            "nhánh kia kiểm tra ký tự A-C-G-T rồi gióng hàng DNA toàn cục với TEM-1, tìm ra tám đột biến điểm. "
            "Khi gom vào từng bộ ba codon, năm đột biến đồng nghĩa bị lọc lại, "
            "chỉ còn ba đột biến sai nghĩa đi tiếp sang cấp độ protein."
        ),
    },
    {
        "id": "s03_policy_contrast",
        "title": "Chính sách điểm DNA vs Protein",
        "text": (
            "Bước sang gióng hàng protein, khung quy hoạch động ba hướng của Needleman Wunsch vẫn giữ nguyên, "
            "nhưng chính sách chấm điểm thay đổi hoàn toàn. "
            "Với bốn chữ cái DNA, mọi cặp khớp đều cộng hai, mọi cặp lệch đều trừ một. "
            "Nhưng với hai mươi amino acid mang kích thước, điện tích và mức bảo tồn rất khác nhau, "
            "hàm điểm phải thay bằng ma trận hai mươi nhân hai mươi Blosum 62, cùng mức phạt gap trừ bốn."
        ),
    },
    {
        "id": "s04_blosum_anatomy",
        "title": "Giải phẫu ma trận BLOSUM62",
        "text": (
            "Nhìn vào bản đồ nhiệt Blosum 62, có hai quy luật khác hẳn DNA. "
            "Thứ nhất, ngay trên đường chéo chính, điểm khớp không hề bằng nhau: "
            "giữ nguyên Alanine phổ biến chỉ cộng bốn, nhưng bảo tồn được Tryptophan hiếm và cồng kềnh "
            "được thưởng tới cộng mười một. "
            "Thứ hai, các ô lệch ngoài đường chéo được thống kê từ những khối protein bảo tồn: "
            "thay thế gần gũi mang điểm dương như Q sang K hay E sang K đạt cộng một; "
            "G sang S bằng không trung tính; còn những thay thế xa lạ bị phạt điểm âm."
        ),
    },
    {
        "id": "s05_dp_similarity",
        "title": "Bảng DP & chỉ số Similarity",
        "text": (
            "Khi chạy quy hoạch động trên lát cắt thật quanh vị trí 102 của TEM-3, "
            "tại ô E gặp K, thuật toán hút điểm cộng một từ Blosum 62 để đạt chín điểm theo hướng chéo, "
            "vượt xa mức không điểm nếu mở gap. "
            "Trên toàn chuỗi 286 vị trí, nhờ cộng thêm hai thay thế điểm dương này, "
            "độ tương đồng Similarity của TEM-3 đạt 99,65%, cao hơn mức khớp tuyệt đối Identity 98,95%."
        ),
    },
    {
        "id": "s06_end_to_end_close",
        "title": "Chuẩn Ambler, kiểm tra chéo & UPGMA",
        "text": (
            "Cuối cùng, đầu ra protein được gắn nhãn tọa độ chuẩn Ambler, "
            "đồng thời khóa kiểm tra chéo khớp tuyệt đối ba trên ba với nhánh phân loại codon. "
            "Khi lặp lại phép gióng hàng Blosum 62 này với các họ enzyme khác, "
            "ma trận khoảng cách một trừ identity sẽ dựng nên cây phân cụm họ hàng, "
            "khép kín trọn vẹn toàn bộ quy trình."
        ),
    },
]


def probe_duration(audio_path: Path) -> float:
    out = subprocess.check_output(
        [
            "ffprobe",
            "-v",
            "error",
            "-show_entries",
            "format=duration",
            "-of",
            "default=noprint_wrappers=1:nokey=1",
            str(audio_path),
        ],
        text=True,
    ).strip()
    return float(out)


def _split_sentences(text: str) -> list[str]:
    parts = [p.strip() for p in text.replace(";", ".").split(".") if p.strip()]
    return [f"{p}." for p in parts]


async def _tts_with_retry(text: str, out_path: Path, max_attempts: int = 8) -> None:
    import edge_tts

    for attempt in range(max_attempts):
        try:
            comm = edge_tts.Communicate(text, voice=VOICE, rate=RATE)
            await asyncio.wait_for(comm.save(str(out_path)), timeout=15.0)
            if out_path.exists() and out_path.stat().st_size > 1000:
                return
        except Exception as exc:
            print(f"    retry {out_path.name} ({attempt + 1}/{max_attempts}): {type(exc).__name__}", flush=True)
        if out_path.exists() and out_path.stat().st_size == 0:
            out_path.unlink()
        await asyncio.sleep(2.0 + attempt)
    raise RuntimeError(f"Failed TTS for {out_path.name}: {text[:60]}")


async def _synthesize_all(audio_dir: Path, overwrite: bool) -> None:
    tmp_dir = audio_dir / "_tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    for seg in SEGMENTS:
        out_path = audio_dir / f"{seg['id']}.mp3"
        if out_path.exists() and out_path.stat().st_size > 1000 and not overwrite:
            print(f"  [TTS] skip existing {seg['id']} ({out_path.stat().st_size} bytes)", flush=True)
            continue
        sentences = _split_sentences(seg["text"])
        chunk_paths: list[Path] = []
        for idx, sent in enumerate(sentences):
            cpath = tmp_dir / f"{seg['id']}_{idx}.mp3"
            if not (cpath.exists() and cpath.stat().st_size > 1000 and not overwrite):
                await _tts_with_retry(sent, cpath)
                await asyncio.sleep(1.5)
            chunk_paths.append(cpath)
        list_file = tmp_dir / f"{seg['id']}_concat.txt"
        list_file.write_text(
            "".join(f"file '{p.resolve().as_posix()}'\n" for p in chunk_paths),
            encoding="utf-8",
        )
        subprocess.run(
            [
                "ffmpeg",
                "-y",
                "-loglevel",
                "error",
                "-f",
                "concat",
                "-safe",
                "0",
                "-i",
                str(list_file),
                "-c:a",
                "libmp3lame",
                "-b:a",
                "128k",
                str(out_path),
            ],
            check=True,
        )
        print(f"  [TTS] {seg['id']} ({out_path.stat().st_size} bytes)", flush=True)


def generate_audio_and_manifest(
    audio_dir: Path | None = None,
    *,
    skip_tts: bool = False,
    overwrite: bool = False,
) -> Path:
    if audio_dir is None:
        audio_dir = Path(__file__).resolve().parent / "audio"
    audio_dir.mkdir(parents=True, exist_ok=True)

    if not skip_tts:
        asyncio.run(_synthesize_all(audio_dir, overwrite=overwrite))

    entries = []
    total = 0.0
    for seg in SEGMENTS:
        mp3_path = audio_dir / f"{seg['id']}.mp3"
        if not mp3_path.exists():
            raise FileNotFoundError(f"Không tìm thấy tệp âm thanh: {mp3_path}")
        dur = probe_duration(mp3_path)
        entries.append(
            {
                "id": seg["id"],
                "title": seg["title"],
                "file": mp3_path.name,
                "duration": round(dur, 3),
                "start_estimate": round(total, 3),
            }
        )
        total += dur

    manifest = {
        "voice": VOICE,
        "rate": RATE,
        "total_duration": round(total, 3),
        "segments": entries,
    }
    manifest_path = audio_dir / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
    return manifest_path


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Sinh audio lồng tiếng và manifest cho video.")
    parser.add_argument("--skip-tts", action="store_true", help="Chỉ đo lại ffprobe từ MP3 có sẵn.")
    args = parser.parse_args()

    path = generate_audio_and_manifest(skip_tts=args.skip_tts)
    data = json.loads(path.read_text(encoding="utf-8"))
    print(f"Đã ghi {path} (tổng thời lượng: {data['total_duration']:.2f}s)")
    for s in data["segments"]:
        print(f"  {s['id']}: {s['duration']:.2f}s (start ~{s['start_estimate']:.2f}s)")
