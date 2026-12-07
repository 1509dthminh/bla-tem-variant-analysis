import csv
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

BLAST_HIT_FIELDS = [
    "query",
    "accession",
    "hit_name",
    "identity_pct",
    "alignment_length",
    "evalue",
    "bit_score",
    "query_coverage_pct",
]


def _variant_sort_key(name: str) -> tuple[int, str]:
    match = re.search(r"(\d+)", name)
    return (int(match.group(1)), name) if match else (10**9, name)


def _load_query_lengths(proteins_fasta: Path) -> dict[str, int]:
    if not proteins_fasta.exists():
        return {}

    lengths: dict[str, int] = {}
    current_name: str | None = None
    seq_len = 0

    with proteins_fasta.open("r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    lengths[current_name] = seq_len
                current_name = line[1:].strip().split()[0]
                seq_len = 0
            else:
                seq_len += len(line)
        if current_name is not None:
            lengths[current_name] = seq_len

    return lengths


def _fetch_ncbi_protein_titles(accessions: list[str], timeout: float = 15.0) -> dict[str, str]:
    titles: dict[str, str] = {}
    if not accessions:
        return titles

    batch_size = 100
    for i in range(0, len(accessions), batch_size):
        batch = accessions[i : i + batch_size]
        params = urllib.parse.urlencode(
            {
                "db": "protein",
                "id": ",".join(batch),
                "retmode": "json",
            }
        )
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?{params}"
        try:
            with urllib.request.urlopen(url, timeout=timeout) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
        except Exception:
            continue

        result = payload.get("result", {})
        for uid, info in result.items():
            if uid == "uids" or not isinstance(info, dict):
                continue
            acc_ver = info.get("accessionversion") or info.get("caption")
            title = info.get("title", "")
            if acc_ver and title:
                titles[acc_ver] = title

    return titles


def _resolve_hit_titles(
    accessions: list[str],
    cache_path: Path | None,
    fetch_missing: bool = True,
) -> dict[str, str]:
    cached: dict[str, str] = {}
    if cache_path is not None and cache_path.exists():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            cached = {}

    missing = [acc for acc in dict.fromkeys(accessions) if acc and acc not in cached]
    if missing and fetch_missing:
        fetched = _fetch_ncbi_protein_titles(missing)
        if fetched:
            cached.update(fetched)
            if cache_path is not None:
                try:
                    cache_path.write_text(
                        json.dumps(cached, ensure_ascii=False, indent=2, sort_keys=True),
                        encoding="utf-8",
                    )
                except Exception:
                    pass

    return cached


def parse_blast_hits(
    file: str | Path,
    *,
    query_lengths: dict[str, int] | None = None,
    hit_titles: dict[str, str] | None = None,
    fetch_titles: bool = True,
) -> list[dict]:
    """Đọc file CSV kết quả BLASTp (NCBI Hit Table CSV hoặc CSV có header chuẩn).

    Trả về list[dict] gồm 8 trường:
    query, accession, hit_name, identity_pct, alignment_length,
    evalue, bit_score, query_coverage_pct.
    """
    path = Path(file)
    if not path.exists():
        raise FileNotFoundError(f"Không tìm thấy file BLAST: {path}")

    with path.open("r", encoding="utf-8", newline="") as f:
        rows = [
            row
            for row in csv.reader(f)
            if row and any(cell.strip() for cell in row) and not row[0].lstrip().startswith("#")
        ]

    if not rows:
        return []

    # Trường hợp 1: CSV đã có dòng header chuẩn
    first_lower = [c.strip().lower() for c in rows[0]]
    if "query" in first_lower and "accession" in first_lower:
        col_idx = {name: idx for idx, name in enumerate(first_lower)}
        hits: list[dict] = []
        for row in rows[1:]:
            hits.append(
                {
                    "query": row[col_idx["query"]].strip(),
                    "accession": row[col_idx["accession"]].strip(),
                    "hit_name": row[col_idx["hit_name"]].strip() if "hit_name" in col_idx else "",
                    "identity_pct": float(row[col_idx["identity_pct"]]),
                    "alignment_length": int(row[col_idx["alignment_length"]]),
                    "evalue": float(row[col_idx["evalue"]]),
                    "bit_score": float(row[col_idx["bit_score"]]),
                    "query_coverage_pct": float(row[col_idx["query_coverage_pct"]]),
                }
            )
        return hits

    # Trường hợp 2: NCBI Hit Table (CSV) không header (12 hoặc 13 cột)
    # Cột: query, subject, %identity, align_len, mismatches, gap_opens,
    #      q_start, q_end, s_start, s_end, evalue, bit_score[, %positives]
    if query_lengths is None:
        default_proteins = Path(__file__).resolve().parent.parent / "results" / "proteins.fasta"
        query_lengths = _load_query_lengths(default_proteins)

    inferred_lengths: dict[str, int] = {}
    parsed_raw: list[tuple[str, str, float, int, int, int, float, float]] = []

    for line_no, row in enumerate(rows, start=1):
        if len(row) < 12:
            raise ValueError(f"{path}:{line_no}: dòng Hit Table cần ít nhất 12 cột, nhận {len(row)}")
        query = row[0].strip()
        accession = row[1].strip()
        identity_pct = float(row[2])
        alignment_length = int(row[3])
        q_start = int(row[6])
        q_end = int(row[7])
        evalue = float(row[10])
        bit_score = float(row[11])

        max_coord = max(q_start, q_end)
        if max_coord > inferred_lengths.get(query, 0):
            inferred_lengths[query] = max_coord

        parsed_raw.append(
            (query, accession, identity_pct, alignment_length, q_start, q_end, evalue, bit_score)
        )

    if hit_titles is None:
        accessions = [item[1] for item in parsed_raw]
        cache_path = path.parent / "hit_titles.json"
        title_map = _resolve_hit_titles(accessions, cache_path=cache_path, fetch_missing=fetch_titles)
    else:
        title_map = hit_titles

    hits = []
    for query, accession, identity_pct, alignment_length, q_start, q_end, evalue, bit_score in parsed_raw:
        q_len = query_lengths.get(query) or inferred_lengths.get(query) or alignment_length
        covered_aa = abs(q_end - q_start) + 1
        q_cov = round(min(100.0, 100.0 * covered_aa / q_len), 2) if q_len > 0 else 0.0

        hits.append(
            {
                "query": query,
                "accession": accession,
                "hit_name": title_map.get(accession, ""),
                "identity_pct": identity_pct,
                "alignment_length": alignment_length,
                "evalue": evalue,
                "bit_score": bit_score,
                "query_coverage_pct": q_cov,
            }
        )

    return hits


def _find_blast_raw_dir(project_dir: Path) -> Path:
    candidates = [
        project_dir / "results" / "blast_raw",
        project_dir / "data" / "raw" / "blast_raw",
    ]
    for candidate in candidates:
        if candidate.exists() and any(candidate.glob("*.csv")):
            return candidate
    raise FileNotFoundError(
        "Không tìm thấy thư mục chứa file CSV BLASTp trong results/blast_raw hoặc data/raw/blast_raw"
    )


def write_top_blast_hits(
    project_dir: Path | None = None,
    raw_dir: Path | None = None,
    top_n: int = 10,
    fetch_titles: bool = True,
) -> Path:
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    if raw_dir is None:
        raw_dir = _find_blast_raw_dir(project_dir)
    else:
        raw_dir = Path(raw_dir)

    csv_files = sorted(raw_dir.glob("*.csv"), key=lambda p: _variant_sort_key(p.stem))
    if not csv_files:
        raise FileNotFoundError(f"Không tìm thấy file CSV nào trong {raw_dir}")

    query_lengths = _load_query_lengths(project_dir / "results" / "proteins.fasta")
    top_rows: list[dict] = []

    for csv_file in csv_files:
        hits = parse_blast_hits(
            csv_file,
            query_lengths=query_lengths,
            fetch_titles=fetch_titles,
        )
        top_rows.extend(hits[:top_n])

    results_dir = project_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)
    output_path = results_dir / "blastp_hits.csv"

    with output_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=BLAST_HIT_FIELDS)
        writer.writeheader()
        writer.writerows(top_rows)

    return output_path


def main(project_dir: Path | None = None) -> None:
    out_path = write_top_blast_hits(project_dir=project_dir)
    print(f"Đã ghi kết quả top BLASTp hits vào: {out_path}")


if __name__ == "__main__":
    main()
