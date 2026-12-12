import time
import urllib.parse
import urllib.request
from pathlib import Path

from fasta_io import read_fasta
from identity_matrix import read_proteins_fasta
from protein_align import check_protein


def parse_homolog_list(path: str | Path) -> list[dict]:
    """Đọc danh sách accession từ file text, bỏ qua dòng trống và dòng comment '#'."""
    list_path = Path(path)
    if not list_path.exists():
        raise FileNotFoundError(f"Không tìm thấy file danh sách homolog: {list_path}")

    entries: list[dict] = []
    with list_path.open("r", encoding="utf-8") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split(None, 3)
            accession = parts[0]
            name = parts[1] if len(parts) >= 2 else accession
            ambler_class = parts[2] if len(parts) >= 3 else ""
            note = parts[3] if len(parts) >= 4 else ""
            entries.append(
                {
                    "accession": accession,
                    "name": name,
                    "ambler_class": ambler_class,
                    "note": note,
                }
            )
    return entries


def _parse_fasta_text(text: str, source_label: str) -> tuple[str, str]:
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    if not lines or not lines[0].startswith(">"):
        raise ValueError(f"{source_label}: phản hồi không phải FASTA hợp lệ")
    if any(line.startswith(">") for line in lines[1:]):
        raise ValueError(f"{source_label}: phản hồi chứa nhiều hơn 1 bản ghi FASTA")

    header = lines[0][1:].strip()
    if not header:
        raise ValueError(f"{source_label}: header FASTA bị trống")
    seq = "".join(lines[1:]).upper()
    check_protein(seq)
    return header, seq


def fetch_ncbi_protein_fasta(accession: str, timeout: float = 15.0) -> tuple[str, str]:
    """Tải 1 trình tự protein dạng FASTA từ NCBI Entrez efetch."""
    params = urllib.parse.urlencode(
        {
            "db": "protein",
            "id": accession,
            "rettype": "fasta",
            "retmode": "text",
        }
    )
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{params}"
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        raw_text = resp.read().decode("utf-8")
    return _parse_fasta_text(raw_text, accession)


def load_or_fetch_homolog(
    accession: str,
    homologs_dir: str | Path,
    *,
    overwrite: bool = False,
    fetcher=fetch_ncbi_protein_fasta,
) -> tuple[str, str, str]:
    """Đọc FASTA từ cache cục bộ nếu đã có, ngược lại tải từ NCBI và lưu file."""
    homologs_path = Path(homologs_dir)
    homologs_path.mkdir(parents=True, exist_ok=True)
    fasta_file = homologs_path / f"{accession}.fasta"

    if fasta_file.exists() and not overwrite:
        header, seq = read_fasta(fasta_file)
        seq = "".join(seq.split()).upper()
        check_protein(seq)
        return header, seq, "cached"

    header, seq = fetcher(accession)
    fasta_file.write_text(f">{header}\n{seq}\n", encoding="utf-8")
    return header, seq, "downloaded"


def build_family_proteins(
    project_dir: str | Path | None = None,
    *,
    overwrite: bool = False,
    fetcher=fetch_ncbi_protein_fasta,
    delay_seconds: float = 0.35,
) -> list[dict]:
    """Tải các protein họ hàng, gộp sau TEM-1 vào results/family_proteins.fasta và in trạng thái."""
    if project_dir is None:
        project_dir = Path(__file__).resolve().parent.parent
    project_dir = Path(project_dir)

    list_path = project_dir / "data" / "raw" / "accession_homologs.txt"
    proteins_path = project_dir / "results" / "proteins.fasta"
    homologs_dir = project_dir / "data" / "raw" / "homologs"
    output_path = project_dir / "results" / "family_proteins.fasta"

    proteins = read_proteins_fasta(proteins_path)
    if "TEM-1" not in proteins:
        raise ValueError(f"Không tìm thấy TEM-1 trong {proteins_path}")
    tem1_seq = "".join(proteins["TEM-1"].split()).upper()
    check_protein(tem1_seq)

    entries = parse_homolog_list(list_path)
    records = [(f"TEM-1", tem1_seq)]
    summary_rows: list[dict] = []

    for idx, entry in enumerate(entries):
        accession = entry["accession"]
        name = entry["name"]
        try:
            orig_header, seq, status = load_or_fetch_homolog(
                accession,
                homologs_dir,
                overwrite=overwrite,
                fetcher=fetcher,
            )
            if status == "downloaded" and delay_seconds > 0 and idx < len(entries) - 1:
                time.sleep(delay_seconds)
            records.append((f"{name} {orig_header}", seq))
            length = len(seq)
        except Exception as exc:
            status = f"error: {exc}"
            length = 0

        print(f"{accession}\t{name}\t{length}\t{status}")
        summary_rows.append(
            {
                "accession": accession,
                "name": name,
                "length": length,
                "status": status,
            }
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as f:
        for header, seq in records:
            f.write(f">{header}\n{seq}\n")

    return summary_rows


def main() -> None:
    build_family_proteins()


if __name__ == "__main__":
    main()
